import logging
import subprocess
import tempfile
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar, TYPE_CHECKING

from CAT_pack.tools.tool_runner import run_tool, tool_output
from CAT_pack.utils.errors import ExternalToolError

if TYPE_CHECKING:
    from CAT_pack.config.settings import RatSettings

log = logging.getLogger("CAT_pack")


@dataclass(frozen=True)
class MapperSettings:
    executable: str
    reference: Path
    threads: int
    interlaced: bool = False
    read_type: str = "short"
    tool: ClassVar[str] = ""
    index_suffixes: ClassVar[tuple[str, ...]] = ()
    long_preset: ClassVar[str] = ""

    def preset(self) -> str | None:
        if not self.long_preset:
            return None
        return self._preset()

    def _preset(self) -> str:
        return self.long_preset if self.read_type == "long" else "sr"

    def index_ready(self) -> bool:
        return bool(self.index_suffixes) and all(
            Path(f"{self.reference}{suffix}").is_file() for suffix in self.index_suffixes
        )

    def get_index_command(self) -> list[str] | None:
        # minimap2 has no index files, it does this during mapping. So return none
        if not self.index_suffixes:
            return None
        return [str(self.executable), "index", str(self.reference)]

    def get_command(self, reads: list[str]) -> list[str]:
        return [
            str(self.executable),
            *self._arguments(),
            "-t", str(self.threads),
            str(self.reference),
            *reads,
        ]

    def _arguments(self) -> list[str]:
        raise NotImplementedError


@dataclass(frozen=True)
class BwaMemSettings(MapperSettings):
    tool: ClassVar[str] = "BWA MEM"
    index_suffixes: ClassVar[tuple[str, ...]] = (".amb", ".ann", ".bwt", ".pac", ".sa")

    def _arguments(self) -> list[str]:
        return ["mem", *(["-p"] if self.interlaced else [])]


@dataclass(frozen=True)
class BwaMem2Settings(BwaMemSettings):
    tool: ClassVar[str] = "BWA-MEM2"
    index_suffixes: ClassVar[tuple[str, ...]] = (".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac")


@dataclass(frozen=True)
class Minimap2Settings(MapperSettings):
    tool: ClassVar[str] = "minimap2"
    long_preset: ClassVar[str] = "map-ont"

    def _arguments(self) -> list[str]:
        return ["-ax", self._preset()]


@dataclass(frozen=True)
class MinibwaSettings(MapperSettings):
    tool: ClassVar[str] = "minibwa"
    index_suffixes: ClassVar[tuple[str, ...]] = (".l2b", ".mbw")
    long_preset: ClassVar[str] = "lr"

    def get_index_command(self) -> list[str] | None:
        return [str(self.executable), "index", "-t", str(self.threads), str(self.reference)]

    def _arguments(self) -> list[str]:
        return ["map", "-x", self._preset()]


def _feed_interlaced_fastq(process: subprocess.Popen, path: Path, errors: list[BaseException]) -> None:
    """Give BWA pairs with headers ending in _1/_2 """
    from CAT_pack.io.parsers import FastqParser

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


def run_mapper(settings: "RatSettings", report) -> None:
    files = settings.files
    mapping = settings.mapping
    tool = mapping.tool
    preset = mapping.preset()

    preset_note = f" -x {preset}" if preset else ""
    log.info(
        "Running %s%s for read mapping. Output: %s. Please cite %s and SAMtools "
        "when using RAT in your publication!", tool, preset_note, files.bam_files[0], tool)
    with (
        tempfile.TemporaryDirectory(prefix="RAT-", dir=files.bam_files[0].parent) as tmp,
        tool_output(tool) as mapper_output,
        tool_output("SAMtools") as samtools_output,
    ):
        try:
            index = mapping.get_index_command()
            if index is None:
                log.info("%s indexes the contigs while mapping.", tool)
            elif mapping.index_ready():
                log.info("Contigs FASTA is already indexed.")
            else:
                log.info("Indexing contigs FASTA...")
                run_tool(index, tool, "index")
        except Exception as error:
            log.exception(error)
            raise ExternalToolError(tool, f"Indexing failed: {error}") from error

        tmp = Path(tmp)
        tmp_bam_file = tmp / "sorted.bam"
        mapper_process = None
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

            mapper_process = subprocess.Popen(
                mapping.get_command(read_arguments),
                stdin=subprocess.PIPE if rewrite_names else None,
                stdout=subprocess.PIPE,
                stderr=mapper_output,
            )
            if rewrite_names:
                feeder = threading.Thread(
                    target=_feed_interlaced_fastq,
                    args=(mapper_process, files.read_files[0], feed_errors),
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

                samtools_process = subprocess.Popen(command, stdin=mapper_process.stdout,
                                                    stdout=samtools_output,
                                                    stderr=samtools_output)
            finally:
                mapper_process.stdout.close()

            samtools_status = samtools_process.wait()
            if feeder is not None:
                feeder.join()
            mapper_status = mapper_process.wait()

            if feed_errors:
                raise feed_errors[0]
            if mapper_status != 0:
                raise ExternalToolError(tool, f"Mapping failed with exit code {mapper_status}.")
            if samtools_status != 0:
                raise ExternalToolError("Samtools", f"Mapping failed due to an unexpected error during samtools running. Error {samtools_status}")

            tmp_bam_file.replace(files.bam_files[0])

        except (OSError, subprocess.CalledProcessError) as error:
            raise ExternalToolError(f"{tool}/SAMtools",
                f"Mapping failed with error: {error}")

        finally:
            for process in (samtools_process, mapper_process):
                if process is not None and process.poll() is None:
                    process.kill()
            if mapper_process is not None and mapper_process.stdin is not None and not mapper_process.stdin.closed:
                try:
                    mapper_process.stdin.close()
                except OSError:
                    pass
            if feeder is not None:
                feeder.join()

            for process in (samtools_process, mapper_process):
                if process is not None:
                    process.wait()
