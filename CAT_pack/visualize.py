#!/usr/bin/env python3
"""Post-process RAT abundance tables into plots."""

from __future__ import annotations

import logging
import math
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
from collections import Counter, defaultdict
from collections.abc import Iterable
from functools import cached_property
from importlib.util import find_spec
from dataclasses import dataclass, field
from pathlib import Path

from CAT_pack import tax
from CAT_pack.config.options import OfficialRank, PlotType
from CAT_pack.config.settings import VisualizeSettings
from CAT_pack.io.parsers import optionally_compressed_handle
from CAT_pack.reads import format_lineage
from CAT_pack.utils.errors import InputError
from CAT_pack.utils.logging import Report

log = logging.getLogger("CAT_pack")

SPECIAL = {"unmapped", "unclassified"}

BLACK = "#000000"
CATEGORIES = {
    "unclassified": "#A0ACBE",
    "unmapped": "#52637B",
    "Other": "#DFE5EB",
}


@dataclass
class TaxonRow:
    lineage: list[str]
    ranks: list[str]
    n_reads: int
    fraction: float
    names: list[str] = field(default_factory=list)


@dataclass
class SampleAbundance:
    name: str
    rows: list[TaxonRow]
    total_reads: int


def _palette(names: Iterable[str]) -> dict[str, str]:
    from matplotlib import colormaps
    from matplotlib.colors import to_hex

    colours = dict(CATEGORIES)
    taxa = [name for name in dict.fromkeys(names) if name not in colours]
    if not taxa:
        return colours

    if len(taxa) <= 10:
        cmap = colormaps["tab10"]
        picks = (cmap(i) for i in range(len(taxa)))
    elif len(taxa) <= 20:
        cmap = colormaps["tab20"]
        picks = (cmap(i) for i in range(len(taxa)))
    else:
        cmap = colormaps["turbo"]
        picks = (cmap((i + 0.5) / len(taxa)) for i in range(len(taxa)))

    colours.update((name, to_hex(colour)) for name, colour in zip(taxa, picks))
    return colours


def _save_fig(fig, path: Path) -> None:
    import matplotlib.pyplot as plt

    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        for ax in fig.axes:
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0, pad=6, colors=BLACK)
            ax.title.set(color=BLACK, fontsize=14, fontweight="bold")
            ax.xaxis.label.set_color(BLACK)
            ax.yaxis.label.set_color(BLACK)
            legend = ax.get_legend()
            if legend:
                legend.set_frame_on(False)
        fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.24, facecolor="white")
    finally:
        plt.close(fig)


def read_complete_abundance(
    path: Path, taxid2name: dict[str, str] | None = None,
) -> list[TaxonRow]:
    rows = []
    with optionally_compressed_handle(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                continue
            raw, reads, fraction = fields[:3]
            lineage = format_lineage(raw or "unclassified", no_stars=True).split(";")
            ranks = fields[4].split(";") if len(fields) > 4 else []
            names = [taxid2name.get(t, t) for t in lineage] if taxid2name else lineage
            rows.append(TaxonRow(lineage, ranks, int(float(reads)), float(fraction), names))
    return rows


def lineage_at_rank(row: TaxonRow, rank: OfficialRank | str) -> str:
    names = row.names or row.lineage
    if not names:
        return "unclassified"
    if names[0] in SPECIAL:
        return names[0]
    for name, level in zip(names, row.ranks):
        if level == rank:
            return name
    return "unclassified"


def collapse_top_n(
    counts: dict[str, float], top: int,
) -> dict[str, float]:
    specials = {}
    regular = {}
    for name, value in counts.items():
        if name in SPECIAL:
            specials[name] = value
        else:
            regular[name] = value

    ordered = sorted(regular.items(), key=lambda item: item[1], reverse=True)
    kept = dict(ordered[:top])
    rest = sum(value for _, value in ordered[top:])
    if rest:
        kept["Other"] = kept.get("Other", 0.0) + rest
    kept.update(specials)
    return kept


def counts_at_rank(sample: SampleAbundance, rank: OfficialRank | str) -> dict[str, float]:
    counts: dict[str, float] = defaultdict(float)
    for row in sample.rows:
        counts[lineage_at_rank(row, rank)] += row.n_reads
    return dict(counts)


@dataclass
class RankAbundance:
    samples: list[SampleAbundance]
    rank: OfficialRank | str
    top: int

    @cached_property
    def fractions(self):
        counts = [counts_at_rank(sample, self.rank) for sample in self.samples]
        totals = Counter()
        for values in counts:
            totals.update(values)

        taxa = list(collapse_top_n(totals, self.top))
        selected = set(taxa) - {"Other"}
        matrix = []
        for sample, values in zip(self.samples, counts):
            other = sum(count for name, count in values.items() if name not in selected)
            row = [other if name == "Other" else values.get(name, 0) for name in taxa]
            matrix.append([count / (sample.total_reads or 1) for count in row])
        return taxa, list(zip(*matrix))


def _sample_ticks(ax, samples: list[SampleAbundance]) -> None:
    names = [sample.name for sample in samples]
    rotate = len(names) > 6 or any(len(name) > 10 for name in names)
    ax.set_xticks(range(len(names)), names, rotation=45 if rotate else 0,
                  ha="right" if rotate else "center")


def plot_stacked_bar(data: RankAbundance, out: Path) -> None:
    import matplotlib.pyplot as plt

    from matplotlib.ticker import PercentFormatter

    taxa, matrix = data.fractions
    colours = _palette(taxa)
    count = len(data.samples)
    fig, ax = plt.subplots(figsize=(max(4, 0.85 * count + 1), 5))
    bottoms = [0.0] * count
    for name, heights in zip(taxa, matrix):
        ax.bar(range(count), heights, bottom=bottoms, width=0.72, label=name,
               color=colours[name])
        bottoms = [b + h for b, h in zip(bottoms, heights)]

    _sample_ticks(ax, data.samples)
    ax.set_ylim(0, 1)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.grid(axis="y", color="#E3EAF0", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_ylabel("Relative abundance")
    ax.set_title(f"Stacked abundance ({data.rank})")
    if taxa:
        handles, labels = ax.get_legend_handles_labels()
        ax.legend(handles[::-1], labels[::-1], bbox_to_anchor=(1, 1), loc="upper left",
                  fontsize=9, ncol=math.ceil(len(taxa) / 20), labelspacing=0.7)
    _save_fig(fig, out)


def plot_heatmap(data: RankAbundance, out: Path) -> None:
    import matplotlib.pyplot as plt

    taxa, matrix = data.fractions
    if not taxa:
        return
    from matplotlib.ticker import PercentFormatter

    rows, columns = len(taxa), len(data.samples)
    fig, ax = plt.subplots(figsize=(max(4, 0.8 * columns), max(3, 0.42 * rows)))
    image = ax.imshow(matrix, aspect="auto", cmap="YlOrRd", vmin=0,
                      vmax=max(map(max, matrix)) or 1, interpolation="nearest")
    _sample_ticks(ax, data.samples)
    ax.set_yticks(range(rows), taxa, fontsize=9)
    ax.set_xticks([i - 0.5 for i in range(columns + 1)], minor=True)
    ax.set_yticks([i - 0.5 for i in range(rows + 1)], minor=True)
    ax.tick_params(which="minor", length=0)
    ax.grid(which="minor", color="white", linewidth=1.2)
    ax.set_title(f"Taxon heatmap ({data.rank})", pad=12)
    colourbar = fig.colorbar(image, ax=ax, pad=0.04, aspect=25, format=PercentFormatter(1))
    colourbar.outline.set_visible(False)
    _save_fig(fig, out)


def write_krona_tsv(sample: SampleAbundance, out: Path) -> Path:
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8") as handle:
        for row in sample.rows:
            if not row.lineage or row.n_reads <= 0:
                continue
            names = row.names or row.lineage
            handle.write(str(row.n_reads) + "\t" + "\t".join(names) + "\n")
    return out


def write_krona(samples: list[SampleAbundance], out: Path) -> None:
    executable = shutil.which("ktImportText")
    with TemporaryDirectory(dir=out) as tmp:
        folder = Path(tmp)
        inputs = []
        used = set()
        for sample in samples:
            base = re.sub(r"[^\w. -]", "_", sample.name).strip(" .") or "sample"
            name = base
            index = 1
            while name.casefold() in used:
                index += 1
                name = f"{base}_{index}"
            used.add(name.casefold())
            filename = "krona.tsv" if len(samples) == 1 else f"krona.{name}.tsv"
            tsv = write_krona_tsv(sample, folder / filename)
            inputs.append(f"{tsv.name},{name}")

        if executable:
            result = subprocess.run(
                [executable, *inputs, "-o", "krona.html"],
                cwd=folder, capture_output=True, text=True, timeout=120,
            )
            html = folder / "krona.html"
            if result.returncode == 0 and html.is_file():
                html.replace(out / html.name)
                log.info("Wrote Krona HTML via ktImportText.")
                return
            log.warning("ktImportText failed: %s", result.stderr.strip() or result.stdout.strip())
        else:
            log.warning("ktImportText not found on PATH; kept Krona TSV only.")

        for tsv in folder.glob("*.tsv"):
            tsv.replace(out / tsv.name)


def load_samples(settings: VisualizeSettings, taxid2name: dict[str, str] | None) -> list[SampleAbundance]:
    samples = []
    for path, name in zip(settings.files.input_files, settings.sample_names):
        rows = read_complete_abundance(path, taxid2name)
        total = sum(row.n_reads for row in rows)
        samples.append(SampleAbundance(name=name, rows=rows, total_reads=total))
        log.info("Loaded %s (%d taxa, %d reads)", name, len(rows), total)
    return samples


def run_visualize(settings: VisualizeSettings, report: Report) -> Path:
    files = settings.files
    out_dir = files.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    sample_count = len(files.input_files)

    active_plots: list[PlotType] = []
    for plot in settings.plots:
        if sample_count < plot.min_samples:
            log.warning("%s needs at least %d samples; skipping.", plot, plot.min_samples)
            continue
        active_plots.append(plot)

    if any(plot.requires_matplotlib for plot in active_plots) and find_spec("matplotlib") is None:
        raise InputError(
            "Plotting dependencies are not installed: matplotlib.",
            hint="Install with: pip install 'CAT_pack[viz]'",
        )

    taxid2name = tax.import_names(files.names) if files.names else None
    report.progress_next()
    samples = load_samples(settings, taxid2name)
    if not any(sample.rows for sample in samples):
        raise InputError("No abundance data loaded.")
    report.progress_next()

    rank_abundance = RankAbundance(samples, settings.rank, settings.top)
    for plot in active_plots:
        match plot:
            case PlotType.stacked_bar:
                plot_stacked_bar(rank_abundance, out_dir / "stacked_bar.png")
            case PlotType.heatmap:
                plot_heatmap(rank_abundance, out_dir / "heatmap.png")
            case PlotType.krona:
                write_krona(samples, out_dir)

    report.progress_next()
    return out_dir
