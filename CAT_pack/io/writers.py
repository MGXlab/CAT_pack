"""Write the shared CAT/BAT classification report format."""
from decimal import Decimal
from itertools import groupby
from pathlib import Path
from typing import TextIO, IO, Literal

import numpy as np

from CAT_pack.io.parsers import format_bitscore
from CAT_pack.results import Classification, ClassificationStatus, ClassificationOrigin, ViralClassification, Lineage
from CAT_pack.tax import Taxonomy, ORF, convert_to_names, convert_to_official_names, WeightedLCA
from CAT_pack.utils.errors import InputError
from CAT_pack.utils.typing import EntityType


class ClassificationWriter:
    """Write headers on creation, then write the array results."""

    def __init__(
        self, classification_out: TextIO, orf_out: TextIO | None = None, *,
        entity_type: EntityType, fraction: Decimal, range_: Decimal,
        branches: set[str], no_stars: bool = False,
        viral_taxonomy: Taxonomy | None = None,
        viral_branches: set[str] | None = None
    ) -> None:
        self.classification_out = classification_out
        self.orf_out = orf_out
        self.entity_type = entity_type
        self.is_bin = entity_type == "bin"
        self.fraction = fraction
        self.range_ = range_
        self.branches = branches
        self.no_stars = no_stars
        self.viral_taxonomy = viral_taxonomy
        self.viral_branches = viral_branches
        self._lineages: dict[tuple[Taxonomy, int], str] = {}
        self._write_headers()

    def _write_headers(self) -> None:
        self.classification_out.write(
            f"# {self.entity_type}\tclassification\treason\tlineage\t"
            f"lineage scores (f: {float(self.fraction)})\n"
        )
        if self.orf_out:
            bin_column = "bin\t" if self.is_bin else ""
            self.orf_out.write(
                f"# ORF\t{bin_column}number of hits (r: {self.range_})\tlineage\ttop bit-score\n"
            )

    def write(self, result: Classification | ViralClassification, entity: int) -> None:
        entity_id = result.entities[entity]
        orfs = result.get_orfs(entity)
        if self.orf_out is not None:
            for orf in range(orfs.start, orfs.stop):
                self.write_orf(result, orf, entity)

        status = result.get_status(entity)
        if status != ClassificationStatus.ASSIGNED:
            self.classification_out.write(
                f"{entity_id}\tno taxid assigned\t{status.reason}\n"
            )
            return
        taxonomy = result.taxonomy
        n_orfs = orfs.stop - orfs.start

        if isinstance(result, ViralClassification):
            origin = result.get_origin(entity)
            weighted = result.get_weighted_lca(entity)

            if origin == ClassificationOrigin.ICTV:
                taxonomy = result.viral_taxonomy

            if origin == ClassificationOrigin.CELLULAR:
                n_assigned = result.n_cellular_orfs[entity]
                total = Decimal(int(weighted.total[entity]))
            else:
                n_assigned = result.n_viral_orfs[entity]
                total = Decimal(
                    int(result.ictv_lca.total[entity])
                    + int(result.viral_lca.total[entity])
                    + int(result.cellular_lca.total[entity])
                )

            reason = (
                f"based on {n_assigned}/{n_orfs} ORFs "
                f"({origin.name}, viral fraction={result.viral_fraction[entity]:.2f})"
            )

            if result.possible_provirus[entity]:
                reason += " [possible provirus]"

        else:
            weighted = result.weighted
            total = Decimal(int(weighted.total[entity]))

            if self.entity_type == EntityType.SEQUENCE:
                reason = f"based on {result.n_w_tax[orfs.start]} hits"
            else:
                reason = f"based on {result.n_orfs_with_taxid[entity]}/{n_orfs} ORFs"

        assignments = result.get_assignments(entity)
        score_strings: dict[int, str] = {}

        for index, assignment in enumerate(assignments, start=1):
            label = "taxid assigned"
            if len(assignments) > 1:
                label += f" ({index}/{len(assignments)})"

            start, end = weighted.lineage_offsets[assignment:assignment + 2]
            lineage = self._lineage_for(taxonomy, int(weighted.assignment_taxon[assignment]))
            score_parts = []
            for value in weighted.lineage_bitscores[start:end][::-1]:
                score = int(value)
                text = score_strings.get(score)
                if text is None:
                    text = f"{Decimal(score) / total:.2f}"
                    score_strings[score] = text
                score_parts.append(text)
            scores = ";".join(score_parts)
            self.classification_out.write(
                f"{entity_id}\t{label}\t{reason}\t{lineage}\t{scores}\n"
            )

    def write_orf(
            self, result: Classification | ViralClassification,
            orf: int, entity: int,
    ) -> None:
        prefix = result.orf_names[orf]
        if self.is_bin:
            prefix += f"\t{result.entities[entity]}"

        taxonomy = result.taxonomy
        alignment = result.alignment

        if isinstance(result, ViralClassification):
            origin = result.orf_origin[orf]

            use_ictv = (
                    origin == ClassificationOrigin.ICTV
                    or (
                            origin == ClassificationOrigin.UNCLASSIFIED
                            and not result.stats.has_hits[orf]
                    )
            )

            if use_ictv:
                stats = result.viral_stats
                taxonomy = result.viral_taxonomy
                alignment = result.viral_alignment
            else:
                stats = result.stats

            row = int(stats.alignment_index[orf])
            taxid = int(stats.lca[orf])
            n_hits = stats.n_hits[orf]
            bitscore = stats.top_bitscore[orf]

        else:
            row = int(result.orf_row[orf])
            taxid = int(result.orf_lca[orf])
            n_hits = result.orf_n_hits[orf]
            bitscore = result.orf_top_bitscore[orf]

        if row == ORF.NO_HIT:
            self.orf_out.write(f"{prefix}\tORF has no hit to database\n")
            return

        if taxid == ORF.NO_TAXID:
            hits = ";".join(alignment.hit_names_of(row))
            lineage = f"no taxid found ({hits})"
        else:
            lineage = self._lineage_for(taxonomy, taxid)

        bitscore = format_bitscore(int(bitscore))
        self.orf_out.write(
            f"{prefix}\t{n_hits}\t{lineage}\t{bitscore}\n"
        )

    def _lineage_for(self, taxonomy: Taxonomy, taxid: int) -> str:
        key = (taxonomy, taxid)
        lineage = self._lineages.get(key)
        if lineage is None:
            taxids = tuple(taxonomy.taxids[position] for position in taxonomy.find_lineage(taxid))
            branches = (self.viral_branches if taxonomy is self.viral_taxonomy else self.branches)
            lineage = Lineage(taxids).format(branches, no_stars=self.no_stars)
            self._lineages[key] = lineage
        return lineage

    def _primary_lineage(
        self, weighted: WeightedLCA, taxonomy: Taxonomy, entity: int,
    ) -> str:
        index = weighted.assignment_entity.searchsorted(entity)

        if (
            index == len(weighted.assignment_entity)
            or weighted.assignment_entity[index] != entity
        ):
            return ""

        taxid = int(weighted.assignment_taxon[index])
        return self._lineage_for(taxonomy, taxid)

    def write_proviruses(
        self, result: ViralClassification, output: TextIO,
    ) -> None:
        """Write entities containing mixed viral and cellular evidence."""

        output.write(
            f"# {self.entity_type}\tclassification_origin\t"
            "viral_orfs\tcellular_orfs\tviral_fraction\t"
            "ictv_lineage\tviral_lineage\tcellular_lineage\n"
        )

        for entity in np.flatnonzero(result.possible_provirus):
            origin = result.get_origin(entity)

            ictv_lineage = self._primary_lineage(
                result.ictv_lca, result.viral_taxonomy, entity
            )

            viral_lineage = self._primary_lineage(
                result.viral_lca, result.taxonomy, entity
            )

            cellular_lineage = self._primary_lineage(
                result.cellular_lca, result.taxonomy, entity
            )

            output.write(
                f"{result.entities[entity]}\t{origin.name}\t"
                f"{result.n_viral_orfs[entity]}\t"
                f"{result.n_cellular_orfs[entity]}\t"
                f"{result.viral_fraction[entity]:.3f}\t"
                f"{ictv_lineage}\t{viral_lineage}\t{cellular_lineage}\n"
            )


def write_names(
    f1: TextIO,
    outf1: IO[str],
    taxid2rank: dict[str, str],
    taxid2name: dict[str, str],
    input_file: Path,
    only_official: bool = False,
    exclude_scores: bool = False,
) -> None:
    line: str | list[str]

    for line in f1:
        if line.startswith("#"):
            line = line[2:].rstrip().split("\t")

            if "lineage" not in line:
                continue

            lineage_index = line.index("lineage")

            scores_index = None
            for i in range(len(line)):
                if line[i].startswith("lineage scores"):
                    scores_index = i

            full_length = len(line)
            break
    else:
        raise InputError(f"{input_file} is not a supported classification file.", path=input_file)

    f1.seek(0)

    for line in f1:
        line = line.rstrip()

        if line.startswith("#"):
            if "lineage" not in line.lstrip("#").lstrip().split("\t"):
                outf1.write(f"{line}\n")
                continue

            if only_official:
                outf1.write(f"{line}\tsuperkingdom\tphylum\tclass\torder\t"
                            "family\tgenus\tspecies\n")
            else:
                outf1.write(f"{line}\tfull lineage names\n")

            continue

        line = line.split("\t")

        if len(line) != full_length:
            # Entry does not have a full annotation.
            # DEVNOTE: Python version 3.11 does not allow backslashes inside expression parts of f-strings
            outf1.write("{0}\n".format("\t".join(line)))
            continue

        if any([c.startswith("no taxid found") for c in line[2:4]]):
            # ORF has database hits but the accession number is not found
            # in the taxonomy files.
            outf1.write("{0}\n".format("\t".join(line)))
            continue

        if line[lineage_index] in {"", "unmapped", "unclassified"}:
            outf1.write("{0}\n".format("\t".join(line)))
            continue

        lineage = line[lineage_index].split(";")

        if scores_index and not exclude_scores:
            scores = line[scores_index].split(";")
        else:
            scores = None

        if only_official:
            names = convert_to_official_names(lineage, taxid2rank, taxid2name, scores)
        else:
            names = convert_to_names(lineage, taxid2rank, taxid2name, scores)

        outf1.write("{0}\t{1}\n".format("\t".join(line), "\t".join(names)))

def write_summary(
    f1: TextIO,
    outf1: IO[str],
    input_file: Path,
    entity_type: Literal[EntityType.CONTIG, EntityType.BIN],
    contig2length: dict[str, int],
    contigs_fasta: Path | None,
) -> None:
    is_contig = entity_type == EntityType.CONTIG
    tool = "CAT" if is_contig else "BAT"
    line: str | list[str]

    for line in f1:
        if line.startswith("#"):
            line = line.rstrip("\r\n").split("\t")

            if line[0] not in {"# contig", "# bin"}:
                continue

            if line[0] != f"# {entity_type}":
                raise InputError(
                    f"{input_file} is not a {tool} classification file.",
                    path=input_file,
                    hint=(
                        "If you want to summarise bin classifications, "
                        "simply don't supply a contigs fasta."
                        if is_contig else
                        "If you want to summarise contig classifications, "
                        "supply a contigs fasta with argument "
                        "[-c / --contigs_fasta]."
                    ),
                )

            try:
                superkingdom_index = line.index("superkingdom")
            except ValueError:
                raise InputError(
                    f"official ranks not found in header of {input_file}. "
                    f"Make sure that the {tool} classification file is named "
                    "with official ranks with "
                    "'CAT_pack add_names --only_official'.",
                    path=input_file,
                ) from None

            break
    else:
        raise InputError(
            "input file does not have a recognisable header.",
            path=input_file,
        )

    official_ranks = [
        "superkingdom", "phylum", "class", "order",
        "family", "genus", "species",
    ]

    # this replaced n_bins and inside cat there was only a n_contigs = len(contig2length)
    n_entities: dict[str, dict[str, int]] = {}
    length: dict[str, dict[str, int]] = {}
    ORFs: dict[str, dict[str, int]] = {}

    for rank in official_ranks:
        n_entities[rank] = {}
        length[rank] = {}
        ORFs[rank] = {}


    n = 0
    n_classified = 0
    total_classified_length = 0
    entity_trace = set()
    doubles = set()

    # go back to the first line
    f1.seek(0)
    for line in f1:
        line = line.rstrip("\r\n")

        if line.startswith("#"):
            continue

        n += 1
        line = line.split("\t")
        entity = line[0]

        if entity in entity_trace:
            doubles.add(entity)
        entity_trace.add(entity)

        if is_contig and entity not in contig2length:
            raise InputError(
                f"contig {entity} in CAT classification file is not found "
                "in supplied contigs fasta file. Are you sure the CAT "
                "classification file is based on the contigs fasta?",
                path=input_file,
            )

        if line[1] == "no taxid assigned":
            continue

        n_classified += 1
        ORFs_on_contig = 0

        if is_contig:
            total_classified_length += contig2length[entity]

            # NOTE that the total number of ORFs on a contig is reported,
            # not only the number of ORFs a classification is based on.
            ORFs_on_contig = int(line[2].split("/")[1].split(" ")[0])

        for i, classification in enumerate(line[superkingdom_index:]):
            classification = classification.rsplit(": ", 1)[0].rstrip("*")
            rank = official_ranks[i]

            n_entities[rank][classification] = (
                n_entities[rank].get(classification, 0) + 1
            )

            if is_contig:
                length[rank][classification] = (
                    length[rank].get(classification, 0)
                    + contig2length[entity]
                )
                ORFs[rank][classification] = (
                    ORFs[rank].get(classification, 0)
                    + ORFs_on_contig
                )

    if len(doubles) != 0:
        raise InputError(
            f"some {entity_type}s have multiple classifications. CAT_pack "
            "summarise currently does not allow for this. "
            f"{entity_type.capitalize()}s with multiple classifications: "
            f"{', '.join(list(doubles))}.",
            path=input_file,
        )

    if is_contig and n != len(contig2length):
        raise InputError(
            "the number of classified contigs is not the same as the "
            "number of contigs in contigs fasta. Are you sure the CAT "
            "classification file is based on the contigs fasta?",
            path=input_file,
        )

    if is_contig:
        n_contigs = len(contig2length)
        total_length = sum(contig2length.values())

        outf1.write(f"# total number of contigs in {contigs_fasta} is {n_contigs:,d} "
                    f"representing {total_length:,d} positions.\n")
        outf1.write(
            f"# {n_classified:,d} contigs have taxonomy assigned ({n_classified / n_contigs * 100:.2f}%) "
            f"representing {total_classified_length:,d} positions "
            f"({total_classified_length / total_length * 100:.2f}%) in {input_file}.\n"
        )

    else:
        outf1.write(
            f"# total number of bins is {n:,d}, of which {n_classified:,d} "
            f"({n_classified / n * 100:.2f}%) have taxonomy assigned.\n"
        )

    outf1.write("#\n")
    outf1.write(f"# rank\tclade\tnumber of {entity_type}s")
    if is_contig:
        outf1.write("\tnumber of ORFs\tnumber of positions")
    outf1.write("\n")

    for rank in official_ranks:
        for clade in sorted(
            n_entities[rank],
            key=lambda x: (
                length[rank][x] if is_contig else n_entities[rank][x]
            ),
            reverse=True,
        ):
            columns = [rank, clade, str(n_entities[rank][clade])]

            if is_contig:
                columns.extend([
                    str(ORFs[rank][clade]),
                    str(length[rank][clade]),
                ])

            outf1.write("\t".join(columns) + "\n")


def top_tabular_alignment(f1: TextIO, outf1: TextIO, top: int, bit_score_column: int) -> None:
    """This code manually does what DIAMOND does with the --top parameter.
    Currently, it is used for MMseqs2 alignment output.
    Sorts and filters one ORF at a time
    """
    cutoff_percent = 100 - top
    for _, lines in groupby(f1, key=lambda line: line.split("\t", 1)[0]):
        hits = [
            (int(line.rstrip().split("\t")[bit_score_column]), line)
            for line in lines
        ]
        hits.sort(key=lambda hit: hit[0], reverse=True)
        cutoff = cutoff_percent * hits[0][0]

        for bitscore, line in hits:
            if bitscore * 100 < cutoff:
                break
            outf1.write(line.rstrip("\r\n") + "\n")
