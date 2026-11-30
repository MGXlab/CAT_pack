"""Shared taxonomic classification engine for CAT and BAT"""
import logging
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace, dataclass
from decimal import Decimal
from functools import lru_cache
from itertools import chain
from math import fsum
from typing import Mapping, Sequence

import numpy as np

from CAT_pack.utils.typing import EntityType
from . import tax
from .io.parsers import AlignmentInput
from .results import Classification, ClassificationStatus, LineageExtension

log = logging.getLogger("CAT_pack")


# DEVNOTE: Add a flowchart in devdocs to make this more clear for non
# Numpy users
class ClassificationEngine:
    """Classify ORFs and combine their total support for one contig or bin."""

    def __init__(
        self, taxonomy: tax.Taxonomy, fastaid2taxid: np.ndarray,
        fraction: Decimal, threads: int = 1,
    ) -> None:
        self.taxonomy = taxonomy
        self.hit2taxon = fastaid2taxid
        self.fraction = fraction
        self.threads = threads

    def classify(
        self, entity_type: EntityType, entity2ORFs: Mapping[str, Sequence[str]], alignment: AlignmentInput,
        rank_extension: bool = False, contig2ORFs: Mapping[str, Sequence[str]] | None = None,
    ) -> Classification:
        log.info(f"Starting classification calculation: {len(entity2ORFs)} {entity_type}.")
        orf_entities_names = sorted(entity2ORFs)
        n_entities = len(orf_entities_names)

        # Flatten ORFs, ordered by contig/bin.
        ORF_names = list(chain.from_iterable(entity2ORFs[name] for name in orf_entities_names))
        n_ORFs = np.array([len(entity2ORFs[name]) for name in orf_entities_names], dtype=np.int64)
        ORF_starts = np.concatenate(([0], np.cumsum(n_ORFs)))
        ORF2contig_or_bin = np.repeat(np.arange(n_entities), n_ORFs)
        ORF2alignment_index, ORF_has_hits, LCA_per_ORF, n_hits_per_ORF, n_w_tax, top_bitscore_per_ORF = (self.per_ORF_stats(ORF_names, alignment))

        # Combine the ORF lowest common ancestors per contig (or bin)
        # and weighted by their top bit score(s)
        weighted_LCAs = tax.WeightedLCA.find(
            self.taxonomy, ORF2contig_or_bin, LCA_per_ORF,
            top_bitscore_per_ORF, self.fraction, n_entities)
        log.info("Finished Weighted LCA")
        assignment_starts = np.searchsorted(weighted_LCAs.assignment_entity, np.arange(n_entities + 1))

        def count_per_entity(ORF_mask: np.ndarray) -> np.ndarray:
            return np.bincount(ORF2contig_or_bin[ORF_mask], minlength=n_entities)

        n_ORFs_with_hits = count_per_entity(ORF_has_hits)
        n_ORFs_with_taxid = count_per_entity(LCA_per_ORF != tax.ORF.NO_TAXID)
        n_assignments = np.diff(assignment_starts)

        # DEVNOTE: For in the devdocs. np.select picks the first matching condition
        classification_status = np.select(
            [n_ORFs == 0, n_ORFs_with_hits == 0, n_ORFs_with_taxid == 0, n_assignments == 0],
            [status.value for status in (
                ClassificationStatus.NO_ORFS, ClassificationStatus.NO_HITS,
                ClassificationStatus.NO_TAXIDS, ClassificationStatus.NO_LINEAGE_SUPPORT)],
            default=ClassificationStatus.ASSIGNED.value,
        )

        result = Classification(
            entity_type=entity_type,
            entities=orf_entities_names,
            status=classification_status,
            orf_offsets=ORF_starts,
            orf_names=ORF_names,
            orf_row=ORF2alignment_index,
            orf_lca=LCA_per_ORF,
            orf_n_hits=n_hits_per_ORF,
            n_w_tax=n_w_tax,
            orf_top_bitscore=top_bitscore_per_ORF,
            n_orfs_with_taxid=n_ORFs_with_taxid,
            assignment_offsets=assignment_starts,
            weighted=weighted_LCAs,
            alignment=alignment,
            taxonomy=self.taxonomy,
        )
        if rank_refinement and contig2ORFs is not None:
            orf_contigs = {orf: contig for contig, orfs in contig2ORFs.items() for orf in orfs}
            result = RankExtension(self.taxonomy).exstend_orf_classification(result, orf_contigs)
            log.info("Rank extension extended %d bin assignments.", len(result.extensions))
        return result

    def per_ORF_stats(self, ORF_names: Sequence[str], alignment: AlignmentInput):
        n_ORFs = len(ORF_names)

        ORF2alignment_index = np.fromiter(
            (alignment.orf_index.get(ORF, tax.ORF.NO_HIT) for ORF in ORF_names), dtype=np.int64, count=n_ORFs)
        ORF_has_hits = ORF2alignment_index != tax.ORF.NO_HIT

        alignment_indices = ORF2alignment_index[ORF_has_hits]
        hits_start = alignment.orf_offsets[alignment_indices]
        hits_end = alignment.orf_offsets[alignment_indices + 1]

        hit_taxids = self.hit2taxon[alignment.hit_ids]
        log.info(f"hit taxonomy lookup: {len(hit_taxids)}accepted hits")
        n_alignment_ORFs = len(alignment.orf_names)
        workers = min(self.threads, max(1, n_alignment_ORFs // 20_000))

        log.info(f"Starting ORF LCA calculation: with {n_alignment_ORFs} alignment ORFs, "
                f"{len(hit_taxids)} accepted hits, and {workers} workers.")
        if workers > 1:
            ORF_bounds = np.linspace(
                0, n_alignment_ORFs, workers + 1, dtype=np.int64
            )
            hit_bounds = alignment.orf_offsets[ORF_bounds]
            offset_batches = (
                alignment.orf_offsets[start:end + 1] - hit_start
                for start, end, hit_start in zip(
                    ORF_bounds[:-1], ORF_bounds[1:], hit_bounds[:-1]
                )
            )
            hit_batches = (
                hit_taxids[start:end]
                for start, end in zip(hit_bounds[:-1], hit_bounds[1:])
            )
            with ThreadPoolExecutor(max_workers=workers) as pool:
                batches = list(pool.map(self.taxonomy.find_LCA_for_ORF,offset_batches, hit_batches))
            alignment_ORF_LCAs = np.concatenate([batch[0] for batch in batches])
            alignment_w_tax = np.concatenate([batch[1] for batch in batches])
        else:
             alignment_ORF_LCAs, alignment_w_tax = self.taxonomy.find_LCA_for_ORF(
                 alignment.orf_offsets, hit_taxids
             )

        LCA_per_ORF = np.full(n_ORFs, tax.ORF.NO_TAXID, dtype=np.int32)
        LCA_per_ORF[ORF_has_hits] = alignment_ORF_LCAs[alignment_indices]

        n_hits_per_ORF = np.zeros(n_ORFs, dtype=np.int64)
        n_hits_per_ORF[ORF_has_hits] = hits_end - hits_start

        n_hits_w_tax_per_ORF = np.zeros(n_ORFs, dtype=np.int64)
        n_hits_w_tax_per_ORF[ORF_has_hits] = alignment_w_tax[alignment_indices]

        top_bitscore_per_ORF = np.zeros(n_ORFs, dtype=np.int64)
        top_bitscore_per_ORF[ORF_has_hits] = alignment.bitscores[hits_start]

        return (ORF2alignment_index, ORF_has_hits, LCA_per_ORF, n_hits_per_ORF,
                n_hits_w_tax_per_ORF, top_bitscore_per_ORF)

# TODO: move to settings/options and make validation for it.
@dataclass(frozen=True)
class VoteSettings:
    majority: float = 0.7   # bitscore, per contig, and contig overal average must be above this majority fraction
    min_support: int = 3    # minimum support that must be in x contig and x orfs in those contigs


class RankExtension:
    def __init__(self, taxonomy: tax.Taxonomy, settings: VoteSettings = VoteSettings()):
        self.taxonomy = taxonomy
        self.settings = settings
        self.rank_codes = taxonomy.rank_codes
        self.lineage = lru_cache()(taxonomy.find_lineage)
        self.ranked_lineage = lru_cache()(self.get_ranked_lineage)

    def get_ranked_lineage(self, taxon)-> tuple[int, ...]:
        """Gives back the lineage enumerated for a taxon id

        for each rank level that is not assenged uet it will return a -1
        """
        lineage = [-1] * len(self.taxonomy.rank_codes)
        for node in reversed(self.lineage(taxon)):
            rank = self.rank_codes[node]
            if rank >= 0: lineage[rank] = node
        return tuple(lineage)

    def get_leaf(self, result, entity) -> int | None:
        """Gives back the taxon if eligible for exstentsion"""
        assignments = result.get_assignments(entity)
        if len(assignments) != 1:
            return None

        taxon = int(result.weighted.assignment_taxon[assignments.start])
        lineage = self.lineage(taxon)

        # This is copied over from the RAT code,
        # would be interesting to see what happens if you try to exstend
        # when the lineage ends on 131567.
        if len(lineage) <= 1 or (len(lineage) == 2 and self.taxonomy.taxids[taxon] == "131567"):
            return None

        if self.ranked_lineage(taxon)[-1] < 0:
            return taxon
        else:
            return None

    def exstend_orf_classification(self, result, ORF2LCA):
        extensions = {}
        for entity in range(len(result)):
            leaf = self.get_leaf(result, entity)
            if leaf is None:
                continue

            orfs = result.get_orfs(entity)
            evidence = []
            for index in range(orfs.start, orfs.stop):
                taxon = int(result.orf_lca[index])
                bitscore = int(result.orf_top_bitscore[index])

                # Check if the ORF has a positive bitscore and taxon assigned to it.
                if taxon >= 0 and bitscore > 0:
                    contig = ORF2LCA[result.orf_names[index]]
                    evidence.append((contig, taxon, bitscore))

            tip = self.vote(leaf, evidence)

            # Check if the new tip isn't the same as the old leaf (tip)
            if tip != leaf:
                # Get the lineage from below the leaf to the new tip
                lineage = tuple(map(int, reversed(self.lineage(tip))))
                nodes = lineage[lineage.index(leaf) + 1:]

                node_totals = defaultdict(float)
                for _, taxon, bitscore in evidence:
                    for ancestor in self.lineage(taxon):
                        node_totals[ancestor] += bitscore

                scores_list = []
                total = sum(score for _, _, score in evidence)
                for node in nodes:
                    scores_list.append(node_totals[node] / total)

                scores = tuple(scores_list)

                extensions[entity] = LineageExtension(nodes, scores)

        return replace(result, extensions=extensions)

    def vote(self, leaf: int, evidence: Sequence[tuple[str, int, int]]) -> int:
        lineage = self.ranked_lineage(leaf)
        known_ranks = [rank for rank, node in enumerate(lineage) if node >= 0]
        start_rank = max(known_ranks) + 1

        for rank in range(start_rank, len(tax.Ranks.RANKS)):
            votes = Counter()
            n_orfs = Counter()
            per_contig = defaultdict(Counter)

            for contig, taxon, bitscore in evidence:
                child = self.ranked_lineage(taxon)[rank]
                # only count ORFs that land on a descendant of the leaf at this rank
                if child < 0 or child == leaf or leaf not in self.lineage(child):
                    continue
                votes[child] += bitscore
                n_orfs[child] += 1
                per_contig[contig][child] += bitscore

            if not votes:
                continue

            best = max(votes, key=votes.get)
            if votes[best] <= self.settings.majority * sum(votes.values()):
                break

            fractions = [contig[best] / sum(contig.values()) for contig in per_contig.values()]
            n_majority = sum(f > self.settings.majority for f in fractions)
            average = fsum(fractions) / len(fractions)

            if n_majority < self.settings.min_support or average <= self.settings.majority:
                break

            leaf = best

        return leaf
