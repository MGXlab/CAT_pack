import logging
import multiprocessing
from pathlib import Path
from tempfile import TemporaryDirectory

from _io import StringIO
from ..config.settings import BatFiles
from ..io.parsers import FastaParser
from ..utils.errors import InputError
from ..utils.logging import Status
from ..utils.memory import get_memory_budget

log = logging.getLogger("CAT_pack")

def run_protein_prediction(settings, report, predictor):
    if predictor in {"pyrodigal", "pyrodigal-gv"}:
        return run_pyrodigal(settings, settings.files, report, predictor)
    raise InputError("Predictor must be pyrodigal or pyrodigal-gv.")


def read_contig_batch(input_paths, max_memory_bytes):
    """Add whole contigs in order.

    Yield before adding a contig that exceeds the estimated memory allowance.
    """
    if max_memory_bytes <= 0:
        raise InputError("The batch memory allowance must be positive.")
    contig_names, sequences, n_bytes = [], [], 0
    for path in input_paths:
        log.info(f"Parsing fasta file: {path}")
        for record in FastaParser(path):
            sequence = record.sequence.encode()
            # The 2048 is an estimation for overhead per contig
            estimated = len(sequence) * 128 + 2048
            if sequences and n_bytes + estimated > max_memory_bytes:
                yield contig_names, sequences
                contig_names, sequences, n_bytes = [], [], 0
            contig_names.append(record.name)
            sequences.append(sequence)
            n_bytes += estimated

    # a catch for the end batch if not filled up completely
    if sequences:
        yield contig_names, sequences


def find_genes(sequence, predictor="pyrodigal"):
    if predictor == "pyrodigal-gv":
        import pyrodigal_gv
        gene_finder = pyrodigal_gv.ViralGeneFinder(meta=True)
    else:
        import pyrodigal
        gene_finder = pyrodigal.GeneFinder(meta=True)
    return gene_finder.find_genes(sequence)


def predict_contig(item):
    header, sequence, predictor = item
    prediction = find_genes(sequence, predictor)
    proteins, gff = StringIO(), StringIO()
    prediction.write_translations(proteins, sequence_id=header)
    prediction.write_gff(gff, sequence_id=header, header=False)
    return proteins.getvalue(), gff.getvalue()


def run_pyrodigal(settings, files, report, predictor="pyrodigal"):
    """Predict proteins from the CAT contigs or the BAT bin files."""

    label = "Pyrodigal-gv" if predictor == "pyrodigal-gv" else "Pyrodigal"
    log.info(f"Running {label} for ORF prediction. Files {files.proteins_fasta}"
        f" and {files.proteins_gff} will be generated.")

    # TODO: find a nicer solution for this
    input_paths = files.bin_paths if isinstance(files, BatFiles) else (files.contigs,)
    n_contigs = 0
    budget = get_memory_budget(settings.memory, settings.threads)

    # work within the temp directory and after completion copy over to the
    # finished file/folder
    with TemporaryDirectory(prefix=".pyrodigal-prot-prediction-", dir=files.proteins_fasta.parent) as tmpdir:
        proteins_fasta = Path(tmpdir) / files.proteins_fasta.name
        proteins_gff = Path(tmpdir) / files.proteins_gff.name

        with multiprocessing.Pool(processes=budget.workers) as pool:
            with open(proteins_fasta, "w") as outf1, open(proteins_gff, "w") as outf2:
                # setup own headers :)
                # https://github.com/the-sequence-ontology/specifications/blob/master/gff3.md
                outf2.write("##gff-version 3\n") # Version must be added following specifications
                outf2.write(f"# CAT_pack protein prediction; predictor={predictor}\n")
                for contig_names, sequences in read_contig_batch(input_paths, budget.batch_bytes):

                    items = zip(contig_names, sequences, (predictor,) * len(contig_names))
                    predictions = pool.map(predict_contig, items, chunksize=1)
                    for protein_text, gff_text in predictions:
                        outf1.write(protein_text)
                        outf2.write(gff_text)

                    n_contigs += len(contig_names)
                    report("Protein prediction", Status.RUNNING, n_contigs, None)
                    # explicit release, to prevent memory growth
                    del predictions, protein_text, gff_text, contig_names, sequences

        proteins_fasta.replace(files.proteins_fasta)
        proteins_gff.replace(files.proteins_gff)
