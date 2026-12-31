"""Shared taxonomic classification engine for CAT and BAT"""
import logging
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from itertools import chain, groupby
from typing import Mapping, Sequence

import numpy as np

from CAT_pack.utils.typing import EntityType
from . import tax
from .io.parsers import AlignmentInput
from .results import Classification, ClassificationStatus, ClassificationOrigin, ORFStats, ViralClassification

log = logging.getLogger("CAT_pack")


# DEVNOTE: Add a flowchart in devdocs to make this more clear for non
# Numpy users
MIN_PIDENT_SPECIES = 90
PIDENT_POWER = 4.0
NON_SPECIES_HIT_WEIGHT = 0.80
DIAGNOSTIC_ORF_MARGIN = 1.02
MIN_SPECIES_PIDENT = 95.0
MIN_SPECIES_ORFS = 2
MIN_SPECIES_DIAGNOSTIC_ORFS = 1
MIN_GENUS_PIDENT = 70.0
BASE_ADAPTIVE_RANGE = 5.0
ADAPTIVE_RANGE_SLOPE = 2.0
CANONICAL_RANKS = {"superkingdom", "domain", "acellular root", "phylum", "class",
                   "order", "family", "genus", "species"}


class ClassificationEngine:
    """Classify ORFs and combine their total support for one contig or bin."""

    def __init__(
        self, taxonomy: tax.Taxonomy, fastaid2taxid: np.ndarray,
        fraction: Decimal, pident_power: Decimal = Decimal("0"),threads: int = 1,
    ) -> None:
        self.taxonomy = taxonomy
        self.hit2taxon = fastaid2taxid
        self.fraction = fraction
        self.pident_power = float(pident_power)
        self.threads = threads

    def classify(
        self, entity_type: EntityType, entity2ORFs: Mapping[str, Sequence[str]], alignment: AlignmentInput,
    ) -> Classification:
        log.info(f"Starting classification calculation: {len(entity2ORFs)} {entity_type}.")
        orf_entities_names = sorted(entity2ORFs)
        n_entities = len(orf_entities_names)

        # Flatten ORFs, ordered by contig/bin.
        ORF_names = list(chain.from_iterable(entity2ORFs[name] for name in orf_entities_names))
        n_ORFs = np.array([len(entity2ORFs[name]) for name in orf_entities_names], dtype=np.int64)
        ORF_starts = np.concatenate(([0], np.cumsum(n_ORFs)))
        ORF2contig_or_bin = np.repeat(np.arange(n_entities), n_ORFs)
        stats = self.per_ORF_stats(ORF_names, alignment)

        if entity_type == EntityType.CONTIG:
            weighted_LCAs = self.sum_taxon_scores(
                alignment, stats, stats.has_hits, ORF2contig_or_bin, n_entities, entity_type,
            )
        else:
            weighted_LCAs = tax.WeightedLCA.find(
                self.taxonomy, ORF2contig_or_bin, stats.lca,
                self.apply_pident_scoring(stats.top_bitscore, stats.top_pident), self.fraction, n_entities,
            )
        log.info("Finished Weighted LCA")
        assignment_starts = np.searchsorted(weighted_LCAs.assignment_entity, np.arange(n_entities + 1))

        def count_per_entity(ORF_mask: np.ndarray) -> np.ndarray:
            return np.bincount(ORF2contig_or_bin[ORF_mask], minlength=n_entities)

        n_ORFs_with_hits = count_per_entity(stats.has_hits)
        n_ORFs_with_taxid = count_per_entity(stats.lca != tax.ORF.NO_TAXID)
        n_assignments = np.diff(assignment_starts)

        # DEVNOTE: For in the devdocs. np.select picks the first matching condition
        classification_status = np.select(
            [n_ORFs == 0, n_ORFs_with_hits == 0, n_ORFs_with_taxid == 0, n_assignments == 0],
            [status.value for status in (
                ClassificationStatus.NO_ORFS, ClassificationStatus.NO_HITS,
                ClassificationStatus.NO_TAXIDS, ClassificationStatus.NO_LINEAGE_SUPPORT)],
            default=ClassificationStatus.ASSIGNED.value,
        )

        return Classification(
            entity_type=entity_type,
            entities=orf_entities_names,
            status=classification_status,
            orf_offsets=ORF_starts,
            orf_names=ORF_names,
            orf_row=stats.alignment_index,
            orf_lca=stats.lca,
            orf_n_hits=stats.n_hits,
            n_w_tax=stats.n_hits_with_taxid,
            orf_top_bitscore=stats.top_bitscore,
            n_orfs_with_taxid=n_ORFs_with_taxid,
            assignment_offsets=assignment_starts,
            weighted=weighted_LCAs,
            alignment=alignment,
            taxonomy=self.taxonomy,
        )

    def sum_taxon_scores(self, alignment, stats, selected, orf2entity, n_entities, entity_type) -> tax.WeightedLCA:
        if alignment.pidents is None:
            log.warning("Percent identity absent. Falling back to per-ORF WeightedLCA.")
            return tax.WeightedLCA.find(
                self.taxonomy, orf2entity[selected], stats.lca[selected],
                stats.top_bitscore[selected], self.fraction, n_entities,
            )

        taxonomy = self.taxonomy
        ranks = taxonomy.ranks
        totals = np.zeros(n_entities, dtype=np.float64)
        assigned, taxa, offsets, lineage, scores = [], [], [0], [], []
        candidates = {}
        for entity, orfs in groupby(np.flatnonzero(selected), key=orf2entity.__getitem__):
            score, pid_sum, bits_sum = defaultdict(float), defaultdict(float), defaultdict(float)
            diagnostic = defaultdict(int)
            supporting_orfs = defaultdict(int)
            for orf in orfs:
                best_weighted, best_raw = {}, {}
                hits = alignment.hits_of(stats.alignment_index[orf])
                for i in range(hits.start, hits.stop):
                    hit = self.hit2taxon[alignment.hit_ids[i]]
                    if hit == tax.ORF.NO_TAXID:
                        continue
                    if hit not in candidates:
                        tid, multiplier = hit, 1.0
                        if entity_type == EntityType.CONTIG:
                            while ranks[tid] != "species" and taxonomy.parents[tid] != tid:
                                tid = taxonomy.parents[tid]
                            if ranks[tid] != "species":
                                tid, multiplier = hit, NON_SPECIES_HIT_WEIGHT
                        candidates[hit] = tid, multiplier
                    tid, multiplier = candidates[hit]
                    bits = int(alignment.bitscores[i])
                    pid = float(alignment.pidents[i]) / 100
                    raw = bits * (pid / 100) ** PIDENT_POWER
                    weight = raw * multiplier
                    if tid not in best_weighted or weight > best_weighted[tid][0]:
                        best_weighted[tid] = weight, bits, pid
                        best_raw[tid] = raw

                if not best_weighted:
                    continue
                totals[entity] += max(w for w, _, _ in best_weighted.values())
                ordered = sorted(best_raw, key=best_raw.get, reverse=True)
                first = ordered[0]
                if len(ordered) == 1 or best_raw[first] > best_raw[ordered[1]] * DIAGNOSTIC_ORF_MARGIN:
                    diagnostic[first] += 1
                for tid, (weight, bits, pid) in best_weighted.items():
                    supporting_orfs[tid] += 1
                    score[tid] += weight
                    pid_sum[tid] += pid * bits
                    bits_sum[tid] += bits

            if not totals[entity]:
                continue
            top = max(score, key=score.get)
            mean_pid = pid_sum[top] / max(bits_sum[top], 1e-9)
            radius = max(BASE_ADAPTIVE_RANGE, ADAPTIVE_RANGE_SLOPE * (100.0 - mean_pid))
            cutoff = (1.0 - radius / 100.0) * score[top]
            winners = [t for t in score if score[t] >= cutoff]
            tid = tax.find_LCA([taxonomy.find_lineage(t) for t in winners])

            if entity_type == EntityType.BIN:
                # Keep the existing ICTV bin gates and mean across all winners.
                mean_pid = sum(pid_sum[t] for t in winners) / sum(bits_sum[t] for t in winners)
                for rank, minimum in (("species", 95.0), ("genus", 70.0)):
                    if ranks[tid] == rank and mean_pid < minimum:
                        tid = taxonomy.parents[tid]
            else:
                if ranks[tid] not in CANONICAL_RANKS:
                    tid = next((t for t in taxonomy.find_lineage(tid)
                                if ranks[t] in CANONICAL_RANKS - {"species"}), taxonomy.root[tid])
                if ranks[tid] == "species" and (
                    mean_pid < MIN_SPECIES_PIDENT or supporting_orfs[tid] < MIN_SPECIES_ORFS
                    or diagnostic[tid] < MIN_SPECIES_DIAGNOSTIC_ORFS
                ):
                    tid = next((t for t in taxonomy.find_lineage(tid)
                                if ranks[t] in CANONICAL_RANKS - {"species"}), taxonomy.root[tid])
                if ranks[tid] == "genus" and mean_pid < MIN_GENUS_PIDENT:
                    tid = next((t for t in taxonomy.find_lineage(tid)
                                if ranks[t] in CANONICAL_RANKS - {"species", "genus"}), taxonomy.root[tid])

            assigned.append(entity)
            taxa.append(tid)
            lineage.extend(taxonomy.find_lineage(tid))
            scores.extend([score[top]] * (len(lineage) - offsets[-1]))
            offsets.append(len(lineage))

        return tax.WeightedLCA(
            totals, np.asarray(assigned, dtype=np.int64), np.asarray(taxa, dtype=np.int64),
            np.asarray(offsets), np.asarray(lineage, dtype=np.int32), np.asarray(scores),
        )

    def per_ORF_stats(self, ORF_names: Sequence[str], alignment: AlignmentInput) -> ORFStats:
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
        top_pident_per_ORF = None
        if alignment.pidents is not None:
            top_pident_per_ORF = np.zeros(n_ORFs, dtype=np.uint16)
            top_pident_per_ORF[ORF_has_hits] = alignment.pidents[hits_start]
            below_threshold = (LCA_per_ORF != tax.ORF.NO_TAXID) & (top_pident_per_ORF < MIN_PIDENT_SPECIES * 100)
            if below_threshold.any():
                LCA_per_ORF[below_threshold] = self.taxonomy.above_species(LCA_per_ORF[below_threshold])

        return ORFStats(
            alignment_index=ORF2alignment_index,
            has_hits=ORF_has_hits,
            lca=LCA_per_ORF,
            n_hits=n_hits_per_ORF,
            n_hits_with_taxid=n_hits_w_tax_per_ORF,
            top_bitscore=top_bitscore_per_ORF,
            top_pident=top_pident_per_ORF,
        )

    def apply_pident_scoring(
            self, bitscores: np.ndarray, pidents: np.ndarray | None,
    ) -> np.ndarray:
        """Returns weighted bitscores for each orf of their top hit"""
        if self.pident_power == 0 or pidents is None:
            return bitscores

        weights = pidents / 10000.0
        np.power(weights, self.pident_power, out=weights)
        np.multiply(weights, bitscores, out=weights)
        np.rint(weights, out=weights)

        weights = weights.astype(np.int64)
        np.maximum(weights, 1, out=weights, where=bitscores > 0)

        return weights

class ViralClassificationEngine:
    """Combine classifications from two databases. 1 viral and 1 GTDB/NR"""
    def __init__(self, engine: ClassificationEngine, viral_engine: ClassificationEngine) -> None:
        self.engine = engine
        self.viral_engine = viral_engine
        self.is_viral_taxid = engine.taxonomy.find_descendants(tax.NCBI_VIRUSES)

    def classify(
        self,
        entity_type: EntityType,
        entity2ORFs: Mapping[str, Sequence[str]],
        alignment: AlignmentInput,
        viral_alignment: AlignmentInput,
    ) -> ViralClassification:
        entities = sorted(entity2ORFs)
        n_entities = len(entities)

        ORF_names = list(chain.from_iterable(
            entity2ORFs[name] for name in entities
        ))

        n_ORFs = np.array(
            [len(entity2ORFs[name]) for name in entities],
            dtype=np.int64,
        )

        ORF_starts = np.concatenate(([0], np.cumsum(n_ORFs)))
        ORF2entity = np.repeat(np.arange(n_entities), n_ORFs)
        ORF_stats = self.engine.per_ORF_stats(ORF_names, alignment)
        viral_ORF_stats = self.viral_engine.per_ORF_stats(ORF_names, viral_alignment)

        classification_origin = self.find_classification_origin(ORF_stats, viral_ORF_stats)

        voting_weights = self.calculate_voting_weights(ORF_stats, viral_ORF_stats, classification_origin)

        def classify_pass(origin, engine, hits, stats):
            selected = classification_origin == origin
            if entity_type == EntityType.CONTIG or origin == ClassificationOrigin.ICTV:
                return engine.sum_taxon_scores(
                    hits, stats, selected, ORF2entity, n_entities, entity_type,
                )
            return tax.WeightedLCA.find(
                engine.taxonomy, ORF2entity[selected], stats.lca[selected],
                voting_weights[selected], self.engine.fraction, n_entities,
            )

        ictv_LCA = classify_pass(ClassificationOrigin.ICTV, self.viral_engine, viral_alignment, viral_ORF_stats)
        viral_LCA = classify_pass(ClassificationOrigin.VIRAL, self.engine, alignment, ORF_stats)
        cellular_LCA = classify_pass(ClassificationOrigin.CELLULAR, self.engine, alignment, ORF_stats)
        viral_ORFs = (
            (classification_origin == ClassificationOrigin.ICTV)
            | (classification_origin == ClassificationOrigin.VIRAL)
        )

        cellular_ORFs = classification_origin == ClassificationOrigin.CELLULAR
        # Routing still uses the original ORF votes, independent of lineage support.
        viral_support = np.bincount(ORF2entity[viral_ORFs], voting_weights[viral_ORFs], minlength=n_entities)
        cellular_support = np.bincount(ORF2entity[cellular_ORFs], voting_weights[cellular_ORFs], minlength=n_entities)
        total_support = viral_support + cellular_support
        viral_fraction = np.divide(
            viral_support,
            total_support,
            out=np.zeros(n_entities, dtype=np.float64),
            where=total_support > 0,
        )

        is_viral = (total_support > 0) & (
                viral_fraction >= float(self.engine.fraction)
        )

        def has_assignment(result: tax.WeightedLCA) -> np.ndarray:
            assigned = np.zeros(n_entities, dtype=bool)
            assigned[result.assignment_entity] = True
            return assigned

        ictv_assigned = has_assignment(ictv_LCA)
        viral_assigned = has_assignment(viral_LCA)
        cellular_assigned = has_assignment(cellular_LCA)

        entity_origin = np.full(
            n_entities,
            ClassificationOrigin.UNCLASSIFIED,
            dtype=np.int8,
        )

        entity_origin[~is_viral & cellular_assigned] = ClassificationOrigin.CELLULAR
        entity_origin[is_viral & viral_assigned] = ClassificationOrigin.VIRAL
        entity_origin[is_viral & ictv_assigned] = ClassificationOrigin.ICTV

        n_viral_ORFs = np.bincount(ORF2entity[viral_ORFs], minlength=n_entities)
        n_cellular_ORFs = np.bincount(ORF2entity[cellular_ORFs], minlength=n_entities)

        # FIXME heuristic implementation of provirus detection. Sorry Tina.
        possible_provirus = (
            (n_viral_ORFs >= 2)
            & (n_cellular_ORFs >= 2)
            & (viral_fraction >= 0.2)
            & (viral_fraction < 0.8)
        )

        return ViralClassification(
            entity_type=entity_type,
            entities=entities,
            orf_offsets=ORF_starts,
            orf_names=ORF_names,
            entity_origin=entity_origin,
            orf_origin=classification_origin,
            stats=ORF_stats,
            viral_stats=viral_ORF_stats,
            ictv_lca=ictv_LCA,
            viral_lca=viral_LCA,
            cellular_lca=cellular_LCA,
            taxonomy=self.engine.taxonomy,
            viral_taxonomy=self.viral_engine.taxonomy,
            alignment=alignment,
            viral_alignment=viral_alignment,
            viral_fraction=viral_fraction,
            n_viral_orfs=n_viral_ORFs,
            n_cellular_orfs=n_cellular_ORFs,
            possible_provirus=possible_provirus,
        )

    def find_classification_origin(self, stats: ORFStats, viral_stats: ORFStats) -> np.ndarray:
        """Find the classification origin for each ORF"""

        has_taxid = stats.lca != tax.ORF.NO_TAXID
        has_viral_taxid = viral_stats.lca != tax.ORF.NO_TAXID

        is_viral = np.zeros(len(stats.lca), dtype=bool)
        is_viral[has_taxid] = self.is_viral_taxid[stats.lca[has_taxid]]
        classification_origin = np.full(
            len(stats.lca),
            ClassificationOrigin.UNCLASSIFIED,
            dtype=np.int8,
        )

        classification_origin[has_taxid] = ClassificationOrigin.CELLULAR
        classification_origin[is_viral] = ClassificationOrigin.VIRAL
        classification_origin[has_viral_taxid] = ClassificationOrigin.ICTV

        competing_asignments = has_taxid & has_viral_taxid & ~is_viral

        # Check if there are any competing assignments
        if np.any(competing_asignments):
            power = self.engine.pident_power

            bitscores = stats.top_bitscore[competing_asignments].astype(np.float64)
            viral_bitscores = viral_stats.top_bitscore[competing_asignments].astype(np.float64)

            if power > 0 and stats.top_pident is not None and viral_stats.top_pident is not None:
                bitscores *= np.power(stats.top_pident[competing_asignments] / 10000.0, power)
                viral_bitscores *= np.power(viral_stats.top_pident[competing_asignments] / 10000.0, power)

            ### Select either ICTV classificatin or cellular abased on which bitscore value is bigger
            classification_origin[competing_asignments] = np.where(
                viral_bitscores >= bitscores,
                ClassificationOrigin.ICTV.value,
                ClassificationOrigin.CELLULAR.value,
            )

        return classification_origin

    def calculate_voting_weights(
            self,
            ORF_stats: ORFStats,
            viral_ORF_stats: ORFStats,
            origin: np.ndarray,
    ) -> np.ndarray:
        """Calculate the contribution of each ORF to the taxonomic assignment vote"""

        weights = np.zeros(len(origin), dtype=np.int64)

        ictv = origin == ClassificationOrigin.ICTV
        viral = origin == ClassificationOrigin.VIRAL
        cellular = origin == ClassificationOrigin.CELLULAR

        weights[ictv] = self.viral_engine.apply_pident_scoring(
            viral_ORF_stats.top_bitscore[ictv],
            None if viral_ORF_stats.top_pident is None else viral_ORF_stats.top_pident[ictv],
        )

        weights[viral] = self.viral_engine.apply_pident_scoring(
            ORF_stats.top_bitscore[viral],
            None if ORF_stats.top_pident is None else ORF_stats.top_pident[viral],
        )

        weights[cellular] = self.engine.apply_pident_scoring(
            ORF_stats.top_bitscore[cellular],
            None if ORF_stats.top_pident is None else ORF_stats.top_pident[cellular],
        )

        return weights
