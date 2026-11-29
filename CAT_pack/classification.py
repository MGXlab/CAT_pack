"""Shared taxonomic classification engine for CAT and BAT"""
import logging
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from decimal import Decimal
from functools import cached_property, lru_cache
from itertools import chain
from math import fsum, isclose
from typing import Iterable, Mapping, Sequence

import numpy as np

from CAT_pack.utils.typing import EntityType
from . import tax
from .io.parsers import AlignmentInput
from .results import Classification, ClassificationStatus, LineageExtension

log = logging.getLogger("CAT_pack")


@dataclass(frozen=True, slots=True)
class DirectHit:
    subject: str
    start: int
    end: int
    bitscore: float

    def overlaps(self, other: "DirectHit") -> bool:
        overlap = min(self.end, other.end) - max(self.start, other.start) + 1
        shorter = min(self.end - self.start, other.end - other.start) + 1
        return 5 * overlap >= 4 * shorter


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

    @cached_property
    def _refinement(self) -> "RankRefinement":
        return RankRefinement(self.taxonomy)

    def classify(
        self, entity_type: EntityType, entity2ORFs: Mapping[str, Sequence[str]], alignment: AlignmentInput,
        *, rank_refinement: bool = False, contig2ORFs: Mapping[str, Sequence[str]] | None = None,
    ) -> Classification:
        """Classify entities and optionally refine CAT or BAT assignments."""
        if rank_refinement and entity_type == EntityType.SEQUENCE:
            raise ValueError("Direct reads require alignment coordinates. Use refine_direct_reads.")
        if rank_refinement and entity_type == EntityType.BIN and contig2ORFs is None:
            raise ValueError("BAT rank refinement requires a contig-to-ORF mapping.")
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
        if rank_refinement:
            orf_contigs = None
            if entity_type == EntityType.BIN and contig2ORFs is not None:
                orf_contigs = {orf: contig for contig, orfs in contig2ORFs.items() for orf in orfs}
            result = self._refinement.refine_orfs(result, orf_contigs)
            log.info("Rank refinement extended %d %s assignments.", len(result.refinements), entity_type)
        return result

    def direct_read_anchors(
        self, result: Classification, read_entities: Iterable[int],
    ) -> dict[str, tuple[int, int]]:
        """Return the entity and anchor taxon for reads eligible for refinement."""
        anchors = {}
        for entity in read_entities:
            anchor = self._refinement.anchor(result, entity)
            if anchor is not None:
                anchors[result.entities[entity]] = entity, anchor
        return anchors

    def refine_direct_reads(
        self, result: Classification, anchors: Mapping[str, tuple[int, int]],
        hits_by_read: Iterable[tuple[str, Sequence[DirectHit]]],
        read_lengths: Mapping[str, int], subject_taxa: Mapping[str, int],
    ) -> Classification:
        """Refine anchored reads from the full hit window, including competing hits."""
        extensions = {}
        for name, hits in hits_by_read:
            entity, anchor = anchors[name]
            extension = self._refinement.refine_read(anchor, hits, read_lengths[name], subject_taxa)
            if extension is not None:
                extensions[entity] = extension
        log.info("Rank refinement extended %d direct read mates.", len(extensions))
        return replace(result, refinements=extensions)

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


class RankRefinement:
    def __init__(self, taxonomy: tax.Taxonomy) -> None:
        self.taxonomy = taxonomy
        self.rank_codes = taxonomy.rank_codes
        self.lineage = lru_cache(maxsize=120_000)(taxonomy.find_lineage)
        self.ranked_lineage = lru_cache(maxsize=120_000)(self._ranked_lineage)

    def _ranked_lineage(self, taxon: int) -> tuple[int, ...]:
        result = [-1] * len(tax.MAJOR_RANKS)
        if taxon >= 0:
            for node in reversed(self.lineage(taxon)):
                rank = int(self.rank_codes[node])
                if rank >= 0:
                    result[rank] = int(node)
        return tuple(result)

    def anchor(self, result: Classification, entity: int) -> int | None:
        assignments = result.get_assignments(entity)
        if len(assignments) != 1:
            return None
        taxon = int(result.weighted.assignment_taxon[assignments.start])
        lineage = self.lineage(taxon)
        if len(lineage) <= 1 or (len(lineage) == 2 and self.taxonomy.taxids[taxon] == "131567"):
            return None
        return taxon if self.ranked_lineage(taxon)[-1] < 0 else None

    def next_rank(self, anchor: int) -> int:
        return max((rank for rank, node in enumerate(self.ranked_lineage(anchor)) if node >= 0),
                   default=-1) + 1

    def extension_nodes(self, anchor: int, tip: int) -> tuple[int, ...]:
        path = tuple(map(int, reversed(self.lineage(tip))))
        return path[path.index(anchor) + 1:]

    def refine_orfs(self, result: Classification, orf_contigs: Mapping[str, str] | None = None) -> Classification:
        extensions = {}
        for entity in range(len(result)):
            anchor = self.anchor(result, entity)
            if anchor is None:
                continue
            orfs = result.get_orfs(entity)
            evidence = []
            for index in range(orfs.start, orfs.stop):
                taxon = int(result.orf_lca[index])
                score = int(result.orf_top_bitscore[index])
                if taxon >= 0 and score > 0:
                    contig = orf_contigs[result.orf_names[index]] if orf_contigs is not None else ""
                    evidence.append((contig, taxon, score))
            tip = self.vote(anchor, evidence, balance_contigs=orf_contigs is not None)
            if tip != anchor:
                total = sum(score for _, _, score in evidence)
                nodes = self.extension_nodes(anchor, tip)
                scores = tuple(sum(score for _, taxon, score in evidence
                                   if node in self.lineage(taxon)) / total for node in nodes)
                extensions[entity] = LineageExtension(nodes, scores)
        return replace(result, refinements=extensions)

    def vote(self, anchor: int, evidence: Sequence[tuple[str, int, int]], *, balance_contigs: bool) -> int:
        for rank in range(self.next_rank(anchor), len(tax.MAJOR_RANKS)):
            votes, counts = Counter(), Counter()
            per_contig = defaultdict(Counter)
            for contig, taxon, score in evidence:
                child = self.ranked_lineage(taxon)[rank]
                if child < 0 or child == anchor or anchor not in self.lineage(child):
                    continue
                votes[child] += score
                counts[child] += 1
                if balance_contigs:
                    per_contig[contig][child] += score

            if not votes:
                continue
            # A strict majority yields a unique winner regardless of ordering.
            child = max(votes, key=votes.get)
            if counts[child] < 2 or 2 * votes[child] <= sum(votes.values()):
                break
            if balance_contigs:
                fractions = [counter[child] / sum(counter.values()) for counter in per_contig.values()]
                supporting_contigs = sum(value > 0.5 and not isclose(value, 0.5, rel_tol=1e-14)
                                         for value in fractions)
                average = fsum(fractions) / len(fractions)
                if supporting_contigs < 2 or average <= 0.5 or isclose(average, 0.5, rel_tol=1e-14):
                    break
            anchor = child
        return anchor

    def refine_read(self, anchor: int, hits: Sequence[DirectHit], length: int,
                    subjects: Mapping[str, int]) -> LineageExtension | None:
        if len(hits) < 2 or not length:
            return None
        best = max(hits, key=lambda hit: hit.bitscore)
        taxon = subjects.get(best.subject, -1)
        if taxon < 0 or best.bitscore < 50 or 5 * (best.end - best.start + 1) < 4 * length:
            return None
        if anchor not in self.lineage(taxon):
            return None

        for rank in range(self.next_rank(anchor), len(tax.MAJOR_RANKS)):
            child = self.ranked_lineage(taxon)[rank]
            if child >= 0:
                break
        else:
            return None

        rival = False
        opposing_score = 0.0
        for hit in hits:
            if hit is best or not best.overlaps(hit):
                continue
            subject = subjects.get(hit.subject, -1)
            lineage = self.lineage(subject) if subject >= 0 else ()
            subject_rank = self.ranked_lineage(subject)[rank]
            is_rival = subject_rank >= 0 and subject_rank != child and anchor in lineage
            rival |= is_rival
            if is_rival or child not in lineage:
                opposing_score = max(opposing_score, hit.bitscore)
        margin = (best.bitscore - opposing_score) / best.bitscore
        if not rival or margin < 0.08 - 1e-12:
            return None
        nodes = self.extension_nodes(anchor, child)
        return LineageExtension(nodes, (margin,) * len(nodes))
