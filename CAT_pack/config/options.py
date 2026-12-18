"""
Here will all the user configurable (with default) classes live, default values can be set here,
and within cli.py classname.value can be called to set the default value correctly
for the argument parser. So that you only have to change the defaults here.
And can easily build or extend classes.
"""
from collections.abc import Iterable
from dataclasses import dataclass, field
from decimal import Decimal
from enum import Enum, StrEnum
from pathlib import Path
from typing import Literal, Self

AlignerName = Literal["diamond", "mmseqs2"]


@dataclass(frozen=True, kw_only=True)
class ExecutionOptions:
    quiet: bool = False
    verbose: bool = False
    debug: bool = False
    threads: int = 1


@dataclass(frozen=True)
class DiamondOptions:
    mode: str = "default"
    no_self_hits: bool = False
    block_size: float = 12.0
    index_chunks: int = 1
    tiny_out: bool = True
    path_to_diamond: Path | None = None


@dataclass(frozen=True)
class MMseqsOptions:
    sensitivity: float = 5.7
    split_memory_limit: str = "0"
    executable: Path | None = None
    gpu: bool = False


@dataclass(frozen=True)
class MemoryOptions:
    low_memory: bool = False
    high_memory: bool = False
    available_memory: int | None = None


@dataclass(frozen=True, kw_only=True)
class SummariseOptions(ExecutionOptions):
    input_file: Path
    output_file: Path
    contigs_fasta: Path | None = None
    force: bool = False

    @property
    def log_path(self) -> Path:
        return self.output_file.with_name(f"{self.output_file.name}.log")


@dataclass(frozen=True, kw_only=True)
class AnnotationOptions(ExecutionOptions):
    database: Path
    proteins: Path | None = None
    alignment: Path | None = None
    range_: Decimal = Decimal("10.0")
    fraction: Decimal = Decimal("0.5")
    log_file: Path | None = None
    output_prefix: Path = Path("out.CAT")
    diamond: DiamondOptions = field(default_factory=DiamondOptions)
    mmseqs: MMseqsOptions = field(default_factory=MMseqsOptions)
    aligner: AlignerName = "diamond"
    top: int = 11
    tmpdir: Path | None = None
    compress: bool = False
    memory: MemoryOptions = field(default_factory=MemoryOptions)
    no_stars: bool = False
    bit_score_column: int = 11

    @property
    def log_path(self) -> Path:
        return self.log_file if self.log_file is not None else Path(f"{self.output_prefix}.log")




@dataclass(frozen=True, kw_only=True)
class CatOptions(AnnotationOptions):
    contigs: Path


@dataclass(frozen=True, kw_only=True)
class BatOptions(AnnotationOptions):
    bins: Path
    bin_suffix: str = ".fna"
    range_: Decimal = Decimal("5")
    fraction: Decimal = Decimal("0.3")
    output_prefix: Path = Path("out.BAT")

class RatMode(str, Enum):
    MCR = "mcr"
    CR = "cr"
    MR = "mr"
    MC = "mc"
    C = "c"
    M = "m"


class ReadType(StrEnum):
    short = "short"
    long = "long"


class Mapper(StrEnum):
    bwa = "bwa"
    bwa_mem2 = "bwa-mem2"
    minimap2 = "minimap2"
    minibwa = "minibwa"


@dataclass(frozen=True, kw_only=True)
class RatOptions(AnnotationOptions):
    contigs_fasta: Path
    mode: RatMode
    output_prefix: Path = Path("out.RAT")
    read_file: tuple[Path, ...] | None = None
    bam_file: tuple[Path, ...] | None = None
    interlaced: bool = False
    alignment_unmapped: Path | None = None
    bin_fasta_or_folder: Path | None = None
    bin_suffix: str = ".fna"
    contigs2classification: Path | None = None
    bin2classification: Path | None = None
    read2classification: bool = False
    unmapped2classification: Path | None = None
    mapping_quality: int = 2
    mapper: Mapper = Mapper.bwa
    read_type: ReadType = ReadType.short
    path_to_bwa: Path | str | None = None
    path_to_samtools: Path | str = 'samtools'
    sort_memory_mib: int | None = None


@dataclass(frozen=True, kw_only=True)
class PrepareOptions(ExecutionOptions):
    db_fasta: Path
    names: Path
    nodes: Path
    acc2tax: Path
    db_dir: Path
    path_to_diamond: Path | None = DiamondOptions.path_to_diamond
    common_prefix: str | None = None
    build_mmseqs2: bool = False
    path_to_mmseqs: Path | None = None
    gpu: bool = False

@dataclass(frozen=True, kw_only=True)
class DownloadOptions(ExecutionOptions):
    db_type: str
    out_dir: Path
    cleanup: bool = False
    no_log: bool = False


@dataclass(frozen=True, kw_only=True)
class AddNamesOptions(ExecutionOptions):
    input_file: Path
    output_file: Path
    database: Path | None = None
    only_official: bool = False
    exclude_scores: bool = False
    force: bool = False

    @property
    def log_path(self) -> Path:
        return self.output_file.with_name(f"{self.output_file.name}.log")


class OfficialRank(StrEnum):
    superkingdom = "superkingdom"
    phylum = "phylum"
    class_ = "class"
    order = "order"
    family = "family"
    genus = "genus"
    species = "species"


class PlotType(StrEnum):
    stacked_bar = "stacked_bar"
    heatmap = "heatmap"
    krona = "krona"
    all = "all"

    @classmethod
    def all_plots(cls) -> tuple[Self, ...]:
        """All concrete plot types (everything except all)."""
        return tuple(plot for plot in cls if plot is not cls.all)

    @classmethod
    def resolve(cls, requested: Iterable[Self]) -> tuple[Self, ...]:
        """Expand 'all' into concrete plot types and deduplicate in order."""
        selected = tuple(requested)
        if cls.all in selected:
            return cls.all_plots()
        return tuple(dict.fromkeys(selected))

    @property
    def requires_matplotlib(self) -> bool:
        return self in {PlotType.stacked_bar, PlotType.heatmap}

    @property
    def min_samples(self) -> int:
        return 2 if self is PlotType.heatmap else 1


@dataclass(frozen=True, kw_only=True)
class VisualizeOptions(ExecutionOptions):
    input_files: tuple[Path, ...]
    out_dir: Path
    database: Path | None = None
    sample_names: tuple[str, ...] | None = None
    rank: OfficialRank = OfficialRank.genus
    top: int = 15
    plots: tuple[PlotType, ...] = (PlotType.all,)
    force: bool = False

    @property
    def log_path(self) -> Path:
        return self.out_dir / "visualize.log"
