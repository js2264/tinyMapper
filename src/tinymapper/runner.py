"""TinyMapperRunner — validates inputs and dispatches to mode modules."""

from __future__ import annotations

import contextlib
import glob
import logging
import re
import shlex
import shutil
import subprocess
import time
from datetime import datetime
from importlib.metadata import version
from pathlib import Path

from tinymapper import _logging
from tinymapper._paths import RunPaths
from tinymapper._programs import check_samtools, log_programs, required_programs
from tinymapper._umi import check_umis
from tinymapper.models import JobSpec, TinyMapperMode

VERSION = version("tinymapper")

logger = logging.getLogger(__name__)

_FASTQ_PATTERNS = [
    ("_R1.fq.gz", "_R2.fq.gz"),
    ("_R1.fastq.gz", "_R2.fastq.gz"),
    ("_nxq_R1.fq.gz", "_nxq_R2.fq.gz"),
    ("_nvq_R1.fq.gz", "_nvq_R2.fq.gz"),
    ("_R1.fq.gz", "_R2.fq.gz"),
    (".end1.fq.gz", ".end2.fq.gz"),
    (".end1.gz", ".end2.gz"),
]

# Single-end fallback patterns (R1 only).
_SINGLE_FASTQ_PATTERNS = [
    "_R1.fq.gz",
    "_R1.fastq.gz",
    "_nxq_R1.fq.gz",
    "_nvq_R1.fq.gz",
    ".fq.gz",
    ".fastq.gz",
]


#: What a run of each mode writes, as its log's last line says it.
_WRITTEN = {
    TinyMapperMode.chip: "BAM files, tracks, peaks and report written",
    TinyMapperMode.rna: "BAM files, tracks and report written",
    TinyMapperMode.atac: "BAM files, tracks, peaks and report written",
    TinyMapperMode.mnase: "BAM files, tracks and report written",
    TinyMapperMode.hic: "contact maps, pairs, track and reports written",
    TinyMapperMode.microc: "contact maps, pairs, tracks, nucleosomes and reports written",
    TinyMapperMode.shotgun: "BAM files, track and report written",
}


def header_parameters(spec: JobSpec) -> dict[str, object]:
    """The run's parameters, as its log's header writes them: the run's hash,
    then each option of the command line, by its long name, as given or by
    default."""
    return {
        "hash": spec.hash,
        "mode": spec.mode.value,
        "sample": spec.sample,
        "genome": spec.genome,
        "output": spec.output,
        "input": spec.input,
        "calibration": spec.calibration,
        "threads": spec.threads,
        "alignment": spec.alignment,
        "filter": spec.filter_opts,
        "blacklist": spec.blacklist,
        "gsize": spec.gsize,
        "duplicates": spec.keep_duplicates,
        "umi": spec.umi,
        "extend-reads": spec.extend_reads_len,
        "hicstuff": spec.hicstuff_opts,
        "restriction": spec.restriction,
        "binning": spec.binning,
        "balance": spec.balance_opts,
        "MNaseSizes": spec.mnase_sizes,
        "as-single-end": spec.as_single_end,
        "keepIntermediate": spec.keep_intermediate,
        "dry-run": spec.dry_run,
    }


class TinyMapperRunner:
    """Orchestrates validation, directory setup and mode dispatch.

    Parameters
    ----------
    spec : JobSpec
        The run.
    command : str
        The command line that started it, which the log's header writes; by
        default, the one ``spec`` gives.
    """

    def __init__(self, spec: JobSpec, command: str | None = None) -> None:
        self.spec = spec
        self.command = command or shlex.join(["tinymapper", *spec.to_cli_args()])
        self.paths = RunPaths(
            outdir=spec.output,
            sample_base=spec.sample_base,
            genome=spec.genome_base,
            hash_=spec.hash,
            input_base=spec.input_base,
            spikein=spec.spikein_base,
            mnase_min=spec.mnase_min_size,
            mnase_max=spec.mnase_max_size,
            mode=spec.mode.value,
            hic_base_rez=spec.hic_base_rez,
        )

    # ------------------------------------------------------------------ #
    #  Public interface                                                    #
    # ------------------------------------------------------------------ #

    def run(self) -> int:
        """Execute the full pipeline.  Returns 0 on success, 1 on failure."""
        spec = self.spec
        paths = self.paths

        self._setup_dirs()
        while paths.logfile.exists():
            # The log is named after the second the run started: another run of
            # the sample started in this one, so this run starts in the next.
            time.sleep(1 - datetime.now().microsecond / 1e6)
            paths.started = datetime.now()
        _logging.write_header(
            paths.logfile,
            version=VERSION,
            started=paths.started,
            cmd=self.command,
            parameters=header_parameters(spec),
        )
        paths.errfile.touch()
        paths.tmpfile.touch()

        from tinymapper._shell import configure_err_file

        configure_err_file(paths.errfile)
        handler = _logging.attach(paths.logfile)
        clock = time.monotonic()

        try:
            self._validate_tools()
            self._validate_genome_index()
            if spec.do_calibration:
                self._validate_genome_index(is_spikein=True)

            sample_r1, sample_r2 = self._resolve_fastq(spec.sample, "sample")
            input_r1: Path | None = None
            input_r2: Path | None = None
            if spec.do_input:
                input_r1, input_r2 = self._resolve_fastq(spec.input, "input")
            if spec.umi:
                # Duplicates by UMI need reads that carry one: the first read
                # of each FASTQ file tells it, before anything is mapped. STAR
                # cuts read names at their first / (--readNameSeparator).
                check_umis(
                    [sample_r1, sample_r2, input_r1, input_r2],
                    cut_at="/" if spec.mode == TinyMapperMode.rna else None,
                    aligner="STAR",
                )

            paired = sample_r2 is not None
            if not paired:
                if spec.is_hic:
                    raise RuntimeError(
                        f"{spec.mode.value} mode requires paired-end reads "
                        "(R2 not found for sample prefix)."
                    )
                if spec.do_calibration:
                    raise RuntimeError(
                        "Spikein calibration requires paired-end reads "
                        "(R2 not found for sample prefix)."
                    )
                if spec.mode != TinyMapperMode.rna and spec.extend_reads_len is None:
                    raise RuntimeError(
                        "Single-end reads detected but --extend-reads was not set.  "
                        "Provide a fragment length (e.g. --extend-reads 200) so that "
                        "bamCoverage can extend single-end reads to the correct size."
                    )
                logger.warning(
                    "Single-end reads detected. "
                    "Fragment-size filtering (MNase) and spikein calibration "
                    "are not available in SE mode."
                )
            elif (
                spec.as_single_end
                and spec.mode == TinyMapperMode.shotgun
                and spec.extend_reads_len is None
            ):
                raise RuntimeError(
                    "--as-single-end requires --extend-reads to be set.  "
                    "Provide a fragment length (e.g. --extend-reads 200) so that "
                    "bamCoverage can extend single-end reads to the correct size."
                )

            self._log_startup(sample_r1, sample_r2)

            from tinymapper.modes import atac, chip, hic, mnase, rna, shotgun

            _MODE_MAP = {
                TinyMapperMode.chip: chip.run,
                TinyMapperMode.rna: rna.run,
                TinyMapperMode.atac: atac.run,
                TinyMapperMode.mnase: mnase.run,
                TinyMapperMode.hic: hic.run,
                TinyMapperMode.microc: hic.run,
                TinyMapperMode.shotgun: shotgun.run,
            }
            _MODE_MAP[spec.mode](
                spec=spec,
                paths=paths,
                sample_r1=sample_r1,
                sample_r2=sample_r2,
                input_r1=input_r1,
                input_r2=input_r2,
                log_file=paths.logfile,
            )

            from tinymapper._stats import write_statistics

            write_statistics(spec, paths, paths.logfile)
            self._cleanup_intermediates()
            self._write_report(time.monotonic() - clock)
            written = "nothing written (dry run)" if spec.dry_run else _WRITTEN[spec.mode]
            logger.info(
                "Pipeline completed successfully: %s after %s",
                written,
                _logging.duration(time.monotonic() - clock),
            )
            return 0

        except Exception as exc:
            logger.error("Pipeline failed: %s", exc)
            self._cleanup_on_failure()
            return 1
        finally:
            _logging.detach(handler)
            paths.tmpfile.unlink(missing_ok=True)
            self._remove_empty_dirs()

    def _write_report(self, seconds: float) -> None:
        """Write the run's report (CONVENTIONS.md § 12). A report that cannot be
        written leaves the run's outputs as they are: it is a warning."""
        if self.spec.dry_run:
            logger.info("Dry run: no report")
            return
        from tinymapper.report import write_report

        try:
            write_report(
                self.spec.output,
                log=self.paths.logfile,
                force=True,
                duration_s=round(seconds),
            )
        except Exception as exc:  # the outputs stand without it
            logger.warning("The report could not be written: %s", exc)

    # ------------------------------------------------------------------ #
    #  Directory setup                                                     #
    # ------------------------------------------------------------------ #

    def _setup_dirs(self) -> None:
        spec = self.spec
        outdir = spec.output
        subdirs = [
            "fastq/genome",
            "fastq/spikein",
            "bam/genome",
            "bam/spikein",
            "tracks",
            "peaks",
            "matrices",
            "pairs",
            "plots",
            "stats",
            "logs",
        ]
        for d in subdirs:
            (outdir / d).mkdir(parents=True, exist_ok=True)

        for name in [spec.sample_base, spec.input_base]:
            if not name:
                continue
            for d in [
                f"fastq/genome/{name}",
                f"fastq/spikein/{name}",
                f"bam/genome/{name}",
                f"bam/spikein/{name}",
                f"tracks/{name}",
                f"peaks/{name}",
                f"matrices/{name}",
                f"pairs/{name}",
                f"plots/{name}",
            ]:
                (outdir / d).mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------ #
    #  Validation                                                          #
    # ------------------------------------------------------------------ #

    def _validate_tools(self) -> None:
        spec = self.spec
        for tool in required_programs(spec):
            if not shutil.which(tool):
                raise RuntimeError(
                    f"{tool} not found in PATH. "
                    f"Install it via: micromamba install -c bioconda {tool}"
                )
        # --umi needs a samtools whose markdup tells duplicates by UMI
        check_samtools(spec)
        if spec.is_hic:
            from tinymapper.modes.hic import check_hicstuff

            check_hicstuff(spec)

    def _validate_genome_index(self, is_spikein: bool = False) -> None:
        spec = self.spec
        genome_prefix = spec.calibration if is_spikein else spec.genome
        genome_base = Path(genome_prefix)
        genome_fa = Path(str(genome_base) + ".fa")
        label = "spikein" if is_spikein else "reference"

        if not genome_fa.exists():
            raise FileNotFoundError(f"{label.capitalize()} genome FASTA not found: {genome_fa}")

        if spec.mode == TinyMapperMode.rna and not is_spikein:
            star_dir = Path(str(genome_base) + "/STAR/")
            if not star_dir.is_dir():
                raise RuntimeError(
                    f"STAR genome index directory not found: {star_dir}\n"
                    f"Build it with: STAR --runMode genomeGenerate "
                    f"--genomeFastaFiles {genome_fa} --genomeDir {star_dir}"
                )
        elif spec.is_hic:
            from tinymapper.modes.hic import BOWTIE2_INDEX, hicstuff_aligner

            # hicstuff aligns with bowtie2 unless its options say otherwise
            # (mapping mode 5spm aligns with bwa, and builds bwa's index if
            # the genome has none).
            if hicstuff_aligner(spec.hicstuff_opts) == "bowtie2":
                for ext in BOWTIE2_INDEX:
                    idx = Path(str(genome_base) + ext)
                    if not idx.exists():
                        raise RuntimeError(
                            f"bowtie2 {label} index file missing: {idx}\n"
                            f"Build it with: bowtie2-build {genome_fa} {genome_base}"
                        )
        else:
            # bwa-mem2 index files are named after the FASTA file.
            for ext in [".0123", ".bwt.2bit.64", ".amb", ".ann", ".pac"]:
                idx = Path(str(genome_fa) + ext)
                if not idx.exists():
                    raise RuntimeError(
                        f"bwa-mem2 {label} index file missing: {idx}\n"
                        f"Build it with: bwa-mem2 index {genome_fa}"
                    )

        # Generate chrom.sizes if missing (non-fatal)
        sizes = Path(str(genome_base) + ".chrom.sizes")
        if not sizes.exists():
            logger.warning("%s chrom.sizes not found; generating from FASTA index", label)
            fai = Path(str(genome_fa) + ".fai")
            subprocess.run(
                f"samtools faidx {genome_fa} && cut -f1-2 {fai} > {sizes}",
                shell=True,
                check=True,
            )

    @staticmethod
    def _resolve_fastq(sample_prefix: str, label: str) -> tuple[Path, Path | None]:
        """Return (R1, R2) paths by trying known FASTQ naming patterns.

        Tries paired-end patterns first.  Falls back to single-end patterns
        (R2 = None) if no paired files are found.
        """
        prefix = Path(sample_prefix)
        for r1_suf, r2_suf in _FASTQ_PATTERNS:
            r1 = prefix.parent / f"{prefix.name}{r1_suf}"
            r2 = prefix.parent / f"{prefix.name}{r2_suf}"
            if r1.exists() and r2.exists():
                if (r1_suf, r2_suf) != _FASTQ_PATTERNS[0]:
                    logger.warning("Found %s FASTQ files: %s & %s", label, r1, r2)
                return r1, r2

        # Try Illumina S## naming pattern
        r1_candidates = [
            f
            for f in glob.glob(str(prefix.parent / f"{prefix.name}*_R1*.gz"))
            if re.search(r"_S\d{1,2}_R1", f)
        ]
        r2_candidates = [
            f
            for f in glob.glob(str(prefix.parent / f"{prefix.name}*_R2*.gz"))
            if re.search(r"_S\d{1,2}_R2", f)
        ]
        if len(r1_candidates) == 1 and len(r2_candidates) == 1:
            logger.warning(
                "Found %s FASTQ files via S## pattern: %s & %s",
                label,
                r1_candidates[0],
                r2_candidates[0],
            )
            return Path(r1_candidates[0]), Path(r2_candidates[0])

        # Fall back to single-end patterns
        for suffix in _SINGLE_FASTQ_PATTERNS:
            r1 = prefix.parent / f"{prefix.name}{suffix}"
            if r1.exists():
                logger.warning(
                    "Found single-end %s FASTQ file: %s (no paired R2 found)",
                    label,
                    r1,
                )
                return r1, None

        raise FileNotFoundError(
            f"{label.capitalize()} FASTQ files not found for prefix: {sample_prefix}\n"
            f"Files must be named e.g. {prefix.name}_R1.fq.gz & {prefix.name}_R2.fq.gz "
            f"(paired-end) or {prefix.name}_R1.fq.gz (single-end)"
        )

    # ------------------------------------------------------------------ #
    #  Logging                                                             #
    # ------------------------------------------------------------------ #

    def _log_startup(self, sample_r1: Path, sample_r2: Path | None) -> None:
        """The run's first records, its log's header having its parameters: the
        run, its reads, its log files, then the programs it runs, with their
        paths and versions (tinymapper._programs)."""
        spec = self.spec
        logger.info(
            "tinymapper v%s: %s run %s of %s", VERSION, spec.mode.value, spec.hash, spec.sample
        )
        if sample_r2 is None or (spec.as_single_end and spec.mode == TinyMapperMode.shotgun):
            logger.info("Reads: %s (single-end)", sample_r1)
        else:
            logger.info("Reads: %s and %s", sample_r1, sample_r2)
        logger.info(
            "Log file: %s; errors of the programs: %s", self.paths.logfile, self.paths.errfile
        )
        # The programs, with their paths and versions, as tinyMapper.sh named them
        log_programs(spec, paired=sample_r2 is not None)

    # ------------------------------------------------------------------ #
    #  Cleanup                                                             #
    # ------------------------------------------------------------------ #

    def _cleanup_intermediates(self) -> None:
        """Remove intermediate SAM/unmapped files when keep_intermediate is False."""
        if self.spec.keep_intermediate:
            return
        p = self.paths
        for path in [
            p.sample_aligned_genome,
            p.sample_aligned_calibration,
            p.sample_non_aligned_calibration,
            p.sample_non_aligned_genome_aligned_calibration,
            p.sample_non_aligned_calibration_aligned_genome,
            p.input_aligned_genome,
            p.input_aligned_calibration,
            p.input_non_aligned_calibration,
            p.input_non_aligned_genome_aligned_calibration,
            p.input_non_aligned_calibration_aligned_genome,
        ]:
            if path.exists():
                path.unlink(missing_ok=True)

        # Unmapped FASTQ gz pairs
        for prefix in [
            p.sample_non_aligned_genome,
            p.sample_non_aligned_calibration,
            p.input_non_aligned_genome,
            p.input_non_aligned_calibration,
        ]:
            for gz in [Path(f"{prefix}.1.gz"), Path(f"{prefix}.2.gz")]:
                gz.unlink(missing_ok=True)

    def _cleanup_on_failure(self) -> None:
        """Remove any files matching this run's hash on failure (skipped with -k)."""
        if self.spec.is_hic:
            from tinymapper.modes.hic import remove_hicstuff_tmp

            remove_hicstuff_tmp(self.spec, self.paths)
        if self.spec.keep_intermediate:
            return
        for path in self.spec.output.rglob(f"*{self.spec.hash}*"):
            if path.suffix not in (".log", ".err") and path.is_file():
                path.unlink(missing_ok=True)

    def _remove_empty_dirs(self) -> None:
        for d in sorted(self.spec.output.rglob("*"), reverse=True):
            if d.is_dir():
                with contextlib.suppress(OSError):
                    d.rmdir()
