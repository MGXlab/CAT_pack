from dataclasses import dataclass
from enum import auto, IntEnum

import numpy as np

from CAT_pack.utils.typing import EntityType
from .io.parsers import AlignmentInput
from .tax import Taxonomy, WeightedLCA


@dataclass(frozen=True, slots=True)
class Lineage:
    taxids: tuple[str, ...]

    def __str__(self) -> str:
        return ";".join(reversed(self.taxids))

    def format(self, branches: set[str], no_stars: bool = False) -> str:
        if no_stars or len(self.taxids) <= 2:
            return str(self)
        taxids = list(self.taxids)
        for index, parent in enumerate(self.taxids[1:]):
            if parent in branches:
                break
            taxids[index] += "*"
        return ";".join(reversed(taxids))


class ClassificationStatus(IntEnum):
    ASSIGNED = auto()
    NO_ORFS = auto()
    NO_HITS = auto()
    NO_TAXIDS = auto()
    NO_LINEAGE_SUPPORT = auto()

    @property
    def reason(self) -> str:
        return {
            ClassificationStatus.NO_ORFS: "no ORFs found",
            ClassificationStatus.NO_HITS: "no hits to database",
            ClassificationStatus.NO_TAXIDS: "hits not found in taxonomy files",
            ClassificationStatus.NO_LINEAGE_SUPPORT: "no lineage reached minimum bit-score support",
        }[self]


class ClassificationOrigin(IntEnum):
    """Origin of a classification

        ICTV and VIRAL are seperate here because NR can also classify viral.
        Viral classifications from NR fall under VIRAL and ICTV under ICTV

    """
    UNCLASSIFIED = auto()
    ICTV = auto()
    VIRAL = auto()
    CELLULAR = auto()


@dataclass(frozen=True, slots=True)
class ORFStats:
    """Alignment and taxonomic statistics per ORF"""
    alignment_index: np.ndarray
    has_hits: np.ndarray
    lca: np.ndarray
    n_hits: np.ndarray
    n_hits_with_taxid: np.ndarray
    top_bitscore: np.ndarray
    top_pident: np.ndarray | None

@dataclass(frozen=True)
class ClassificationResult:
    entity_type: EntityType
    entities: list[str]
    orf_offsets: np.ndarray
    orf_names: list[str]

    def __len__(self) -> int:
        return len(self.entities)

    def get_orfs(self, entity: int) -> slice:
        return slice(self.orf_offsets[entity], self.orf_offsets[entity + 1])

    def get_status(self, entity: int) -> ClassificationStatus:
        return ClassificationStatus(int(self.status[entity]))

    def get_assignments(self, entity: int) -> range:
        return range(self.assignment_offsets[entity], self.assignment_offsets[entity + 1])

@dataclass(frozen=True)
class Classification(ClassificationResult):
    """Classification of all contigs or bins "entities"
        stored as 1d numpy arrays"""
    status: np.ndarray
    orf_row: np.ndarray
    orf_lca: np.ndarray
    orf_n_hits: np.ndarray
    n_w_tax: np.ndarray
    orf_top_bitscore: np.ndarray
    n_orfs_with_taxid: np.ndarray
    assignment_offsets: np.ndarray
    weighted: WeightedLCA
    alignment: AlignmentInput
    taxonomy: Taxonomy

    @property
    def n_assigned(self) -> int:
        return int(np.count_nonzero(self.status == ClassificationStatus.ASSIGNED.value))

@dataclass(frozen=True)
class ViralClassification(ClassificationResult):
    entity_origin: np.ndarray
    orf_origin: np.ndarray
    stats: ORFStats
    viral_stats: ORFStats
    ictv_lca: WeightedLCA
    viral_lca: WeightedLCA
    cellular_lca: WeightedLCA
    taxonomy: Taxonomy
    viral_taxonomy: Taxonomy
    alignment: AlignmentInput
    viral_alignment: AlignmentInput
    viral_fraction: np.ndarray
    n_viral_orfs: np.ndarray
    n_cellular_orfs: np.ndarray
    possible_provirus: np.ndarray

    def get_origin(self, entity: int) -> ClassificationOrigin:
        return ClassificationOrigin(int(self.entity_origin[entity]))

    def get_status(self, entity: int) -> ClassificationStatus:
        if self.get_origin(entity) != ClassificationOrigin.UNCLASSIFIED:
            return ClassificationStatus.ASSIGNED

        orfs = self.get_orfs(entity)

        if orfs.start == orfs.stop:
            return ClassificationStatus.NO_ORFS

        if not (
            self.stats.has_hits[orfs].any()
            or self.viral_stats.has_hits[orfs].any()
        ):
            return ClassificationStatus.NO_HITS

        if self.n_viral_orfs[entity] + self.n_cellular_orfs[entity] == 0:
            return ClassificationStatus.NO_TAXIDS

        return ClassificationStatus.NO_LINEAGE_SUPPORT

    def get_weighted_lca(self, entity: int) -> WeightedLCA:
        origin = self.get_origin(entity)

        if origin == ClassificationOrigin.ICTV:
            return self.ictv_lca
        if origin == ClassificationOrigin.VIRAL:
            return self.viral_lca
        if origin == ClassificationOrigin.CELLULAR:
            return self.cellular_lca

    def get_assignments(self, entity: int) -> range:
        weighted = self.get_weighted_lca(entity)
        start, end = weighted.assignment_entity.searchsorted(
            [entity, entity + 1]
        )
        return range(start, end)

    @property
    def n_assigned(self) -> int:
        return int(np.count_nonzero(
            self.entity_origin != ClassificationOrigin.UNCLASSIFIED
        ))

    @property
    def n_viral(self) -> int:
        return int(np.count_nonzero(
            (self.entity_origin == ClassificationOrigin.ICTV)
            | (self.entity_origin == ClassificationOrigin.VIRAL)
        ))

    @property
    def n_cellular(self) -> int:
        return int(np.count_nonzero(
            self.entity_origin == ClassificationOrigin.CELLULAR
        ))

    @property
    def n_proviruses(self) -> int:
        return int(np.count_nonzero(self.possible_provirus))