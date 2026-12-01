import logging
import subprocess
import tempfile
import threading
from pathlib import Path

from CAT_pack.config.settings import RatSettings
from CAT_pack.io.parsers import FastqParser
from CAT_pack.tools.tool_runner import run_tool, tool_output
from CAT_pack.utils.errors import ExternalToolError


def _feed_interlaced_fastq(process: subprocess.Popen, path: Path, errors: list[BaseException]) -> None:
    """Give BWA pairs with headers ending in _1/_2 """
    try:
        for chunk in FastqParser(path, interlaced=True).iter_bwa_fastq():
            process.stdin.write(chunk)
    except BrokenPipeError:
        pass
    except Exception as error:
        errors.append(error)
    finally:
        if process.stdin is not None and not process.stdin.closed:
            try:
                process.stdin.close()
            except BrokenPipeError:
                pass


def check_index(contigs_fasta: Path, mapper: str = "bwa") -> bool:
    suffixes = ((".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac")
                if mapper == "bwa-mem2" else (".amb", ".ann", ".bwt", ".pac", ".sa"))
    return all(
        Path(f"{contigs_fasta}{suffix}").is_file()
        for suffix in suffixes
    )




def run_bwa_mem(settings: RatSettings, report)-> None:
    files = settings.files
    tool = "BWA-MEM2" if settings.mapper == "bwa-mem2" else "BWA MEM"

    log = logging.getLogger("CAT_pack")
    log.info(
        "Running %s for read mapping. Output: %s. Please cite %s and SAMtools "
        "when using RAT in your publication!", tool, files.bam_files[0], tool)
    with (
        tempfile.TemporaryDirectory(prefix="RAT-", dir=files.bam_files[0].parent) as tmp,
        tool_output(tool) as bwa_output,
        tool_output("SAMtools") as samtools_output,
    ):
        try:
            if check_index(files.contigs_fasta, settings.mapper):
                log.info("Contigs FASTA is already indexed.")
            else:
                log.info("Indexing contigs FASTA...")
                run_tool([str(settings.bwa), "index", str(files.contigs_fasta)],
                    tool,"index")
        except Exception as error:
            log.exception(error)
            raise ExternalToolError(tool, f"Indexing failed: {error}") from error

        tmp = Path(tmp)
        tmp_bam_file = tmp / "sorted.bam"
        bwa_process = None
        samtools_process = None
        feeder = None
        feed_errors: list[BaseException] = []
        try:
            log.info("Running %s...", tool)

            # _1/_2 names are paired here and rewritten to the shared stem.
            # BWA -p only pairs identical names and a trailing /digit.
            rewrite_names = settings.interlaced and files.normalize_interlaced_names
            read_arguments = (
                ["-"] if rewrite_names
                else [str(path) for path in files.read_files[:1 if settings.interlaced else None]]
            )
            bwa_command = [
                str(settings.bwa), "mem",
                *(["-p"] if settings.interlaced else []),
                "-t", str(max(1, settings.threads)),
                str(files.contigs_fasta),
                *read_arguments,
            ]

            bwa_process = subprocess.Popen(
                bwa_command,
                stdin=subprocess.PIPE if rewrite_names else None,
                stdout=subprocess.PIPE,
                stderr=bwa_output,
            )
            if rewrite_names:
                feeder = threading.Thread(
                    target=_feed_interlaced_fastq,
                    args=(bwa_process, files.read_files[0], feed_errors),
                )
                feeder.start()


            try:
                command = [
                    str(settings.samtools), "sort",
                    "-@", str(max(1, settings.threads // 2)),
                    "-O", "BAM",
                    "-T", str(tmp / "sort"),
                    "-o", str(tmp_bam_file),
                    "-"
                ]
                if settings.sort_memory_mib is not None:
                    command[2:2] = ["-m", f"{settings.sort_memory_mib}M"]

                samtools_process = subprocess.Popen(command, stdin=bwa_process.stdout,
                                                    stdout=samtools_output,
                                                    stderr=samtools_output)
            finally:
                bwa_process.stdout.close()

            samtool_status = samtools_process.wait()
            if feeder is not None:
                feeder.join()
            bwa_status = bwa_process.wait()

            if feed_errors:
                raise feed_errors[0]
            if bwa_status != 0:
                raise ExternalToolError(tool, f"Mapping failed with exit code {bwa_status}.")
            if samtool_status != 0:
                raise ExternalToolError("Samtools", f"Mapping failed due to an unexpected error during samtools running. Error {samtool_status}")

            tmp_bam_file.replace(files.bam_files[0])

        except (OSError, subprocess.CalledProcessError) as error:
            raise ExternalToolError(f"{tool}/SAMtools",
                f"Mapping failed with error: {error}")

        finally:
            for process in (samtools_process, bwa_process):
                if process is not None and process.poll() is None:
                    process.kill()
            if bwa_process is not None and bwa_process.stdin is not None and not bwa_process.stdin.closed:
                try:
                    bwa_process.stdin.close()
                except OSError:
                    pass
            if feeder is not None:
                feeder.join()

            for process in (samtools_process, bwa_process):
                if process is not None:
                    process.wait()

    return None
