"""Shared alignment, filtering and track-generation helpers.

Each mode module calls these helpers rather than building command strings
directly.  All functions accept a ``JobSpec``, a ``RunPaths`` instance,
optional FASTQ paths, and a log file path.
"""

from __future__ import annotations

import logging
import subprocess
from pathlib import Path

from tinymapper._paths import RunPaths
from tinymapper._shell import run_cmd
from tinymapper.models import JobSpec

logger = logging.getLogger(__name__)

# Filter options to use for single-end BAMs (no paired-in-sequencing flags).
_SE_FILTER_OPTS = "-F 0x004 -q 10"


def _ensure_parent(path: Path) -> None:
    """Create parent directory if it doesn't exist (defensive mkdir -p).

    Protects against concurrent runs where another job's cleanup may have
    removed a shared output subdirectory between ``_setup_dirs`` and the
    actual file write.
    """
    path.parent.mkdir(parents=True, exist_ok=True)


# ------------------------------------------------------------------ #
#  Alignment                                                          #
# ------------------------------------------------------------------ #


def align_bwamem2_paired(
    spec: JobSpec,
    genome_prefix: str,
    r1: Path,
    r2: Path,
    out_sam: Path,
    unmapped_prefix: Path,
    log_file: Path,
) -> None:
    """Run bwa-mem2 in paired-end mode and extract unmapped pairs."""
    _ensure_parent(out_sam)
    _ensure_parent(unmapped_prefix)
    genome_fa = f"{genome_prefix}.fa"
    aln = f" {spec.alignment}" if spec.alignment else ""
    cmd = f"bwa-mem2 mem{aln} -v 1 -t {spec.threads} {genome_fa} {r1} {r2} > {out_sam}"
    run_cmd(cmd, log_file, spec.dry_run)
    # Extract pairs where both mates are unmapped (mirrors bowtie2 --un-conc-gz).
    cmd_unmapped = (
        f"samtools fastq -@ {spec.threads} -f 12 -F 256 -c 6 "
        f"-1 {unmapped_prefix}.1.gz -2 {unmapped_prefix}.2.gz "
        f"{out_sam}"
    )
    run_cmd(cmd_unmapped, log_file, spec.dry_run)


def align_bwamem2_single(
    spec: JobSpec,
    genome_prefix: str,
    r1: Path,
    r2: Path,
    out_sam: Path,
    log_file: Path,
) -> None:
    """Run bwa-mem2 treating R1 and R2 as independent single-end reads."""
    _ensure_parent(out_sam)
    genome_fa = f"{genome_prefix}.fa"
    aln = f" {spec.alignment}" if spec.alignment else ""
    # Cat both files so each read is aligned independently (same as bowtie2 -U r1,r2).
    cmd = f"cat {r1} {r2} | bwa-mem2 mem{aln} -v 1 -t {spec.threads} {genome_fa} - > {out_sam}"
    run_cmd(cmd, log_file, spec.dry_run)


def align_bwamem2_se(
    spec: JobSpec,
    genome_prefix: str,
    r1: Path,
    out_sam: Path,
    log_file: Path,
) -> None:
    """Run bwa-mem2 with a single read file (true single-end data)."""
    _ensure_parent(out_sam)
    genome_fa = f"{genome_prefix}.fa"
    aln = f" {spec.alignment}" if spec.alignment else ""
    cmd = f"bwa-mem2 mem{aln} -v 1 -t {spec.threads} {genome_fa} {r1} > {out_sam}"
    run_cmd(cmd, log_file, spec.dry_run)


# ------------------------------------------------------------------ #
#  SAMtools filtering                                                  #
# ------------------------------------------------------------------ #


def _markdup_stats_option(markdup_stats: Path | None) -> str:
    """samtools markdup's option writing its statistics to a file (``-f``)."""
    if markdup_stats is None:
        return ""
    _ensure_parent(markdup_stats)
    return f"-f {markdup_stats} "


def filter_bam_paired(
    spec: JobSpec,
    in_sam: Path,
    out_bam: Path,
    log_file: Path,
    markdup_stats: Path | None = None,
) -> None:
    """fixmate → sort → markdup → view (filter) → sort → BAM, then index.

    With --umi, markdup tells duplicates by UMI too (``spec.markdup_umi_option``).
    markdup_stats: where samtools markdup writes its statistics, if anywhere.
    """
    _ensure_parent(out_bam)
    so = spec.samtools_thread_opts
    rd = spec.remove_duplicates_flag
    fo = spec.filter_opts
    umi = spec.markdup_umi_option
    stats = _markdup_stats_option(markdup_stats)
    cmd = (
        f"samtools fixmate {so} -m {in_sam} - "
        f"| samtools sort {so} -T {in_sam}_sorting - "
        f"| samtools markdup {so} {rd} {umi}{stats}- - "
        f"| samtools view {so} {fo} -1 -b - "
        f"| samtools sort --write-index {so} -l 9 -T {in_sam}_sorting2 -o {out_bam}"
    )
    run_cmd(cmd, log_file, spec.dry_run)


def filter_bam_single(
    spec: JobSpec,
    in_sam: Path,
    out_bam: Path,
    log_file: Path,
    filter_opts: str = _SE_FILTER_OPTS,
    markdup_stats: Path | None = None,
) -> None:
    """sort → view (filter) → markdup → sort → BAM, then index (no fixmate for SE).

    Duplicates among the reads passing the filter are only flagged (0x400), not
    removed: the BAM and the reads macs3 sees are unchanged, and the track steps
    skip flagged reads (``spec.exclude_duplicates_flag``).  Not run with --duplicates.
    With --umi, markdup tells duplicates by UMI too (``spec.markdup_umi_option``).
    markdup_stats: where samtools markdup writes its statistics, if anywhere.
    """
    _ensure_parent(out_bam)
    so = spec.samtools_thread_opts
    fo = filter_opts
    umi = spec.markdup_umi_option
    stats = _markdup_stats_option(None if spec.keep_duplicates else markdup_stats)
    markdup = "" if spec.keep_duplicates else f"| samtools markdup {so} {umi}{stats}- - "
    cmd = (
        f"samtools sort {so} -T {in_sam}_sorting {in_sam} "
        f"| samtools view {so} {fo} -1 -b - "
        f"{markdup}"
        f"| samtools sort --write-index {so} -l 9 -T {in_sam}_sorting2 -o {out_bam}"
    )
    run_cmd(cmd, log_file, spec.dry_run)


# ------------------------------------------------------------------ #
#  Track generation                                                  #
# ------------------------------------------------------------------ #


def _extend_reads_option(extend_reads: bool | int | None) -> str:
    """deepTools --extendReads option.

    ``True`` lets deepTools take the fragment length from the read pairs, so it
    is only valid for paired-end BAMs; single-end BAMs need an explicit length
    (``int``).  ``False``/``None`` disables extension.
    """
    if isinstance(extend_reads, bool):
        return "--extendReads" if extend_reads else ""
    if isinstance(extend_reads, int):
        return f"--extendReads {extend_reads}"
    return ""


def bam_coverage_cpm(
    spec: JobSpec,
    bam: Path,
    out_bw: Path,
    log_file: Path,
    extend_reads: bool | int | None = True,
    extra_flags: str = "",
) -> None:
    """bamCoverage with CPM normalisation."""
    _ensure_parent(out_bw)
    bl = spec.blacklist_options
    dup = spec.exclude_duplicates_flag
    extend = _extend_reads_option(extend_reads)
    cmd = (
        f"bamCoverage "
        f"--bam {bam} "
        f"--outFileName {out_bw} "
        f"--binSize 1 "
        f"--numberOfProcessors {spec.threads} "
        f"{bl} "
        f"--normalizeUsing CPM "
        f"--skipNonCoveredRegions "
        f"{extend} "
        f"{dup} "
        f"{extra_flags}"
    )
    run_cmd(cmd, log_file, spec.dry_run)


def bam_coverage_scaled(
    spec: JobSpec,
    bam: Path,
    out_bw: Path,
    scale_factor: float,
    log_file: Path,
) -> None:
    """bamCoverage with a fixed scale factor (spikein calibration)."""
    _ensure_parent(out_bw)
    bl = spec.blacklist_options
    dup = spec.exclude_duplicates_flag
    cmd = (
        f"bamCoverage "
        f"--bam {bam} "
        f"--outFileName {out_bw} "
        f"--binSize 1 "
        f"--numberOfProcessors {spec.threads} "
        f"{bl} "
        f"--normalizeUsing None "
        f"--scaleFactor {scale_factor} "
        f"--skipNonCoveredRegions "
        f"--extendReads "
        f"{dup}"
    )
    run_cmd(cmd, log_file, spec.dry_run)


def bam_compare(
    spec: JobSpec,
    sample_bam: Path,
    input_bam: Path,
    out_bw: Path,
    log_file: Path,
    *,
    operation: str = "ratio",
    extend_reads: bool | int | None = True,
) -> None:
    """bamCompare (sample / input ratio or log2 ratio track)."""
    _ensure_parent(out_bw)
    bl = spec.blacklist_options
    dup = spec.exclude_duplicates_flag
    extend = _extend_reads_option(extend_reads)
    cmd = (
        f"bamCompare "
        f"-b1 {sample_bam} -b2 {input_bam} "
        f"--outFileName {out_bw} "
        f"--scaleFactorsMethod readCount "
        f"--operation {operation} "
        f"--skipZeroOverZero "
        f"--skipNAs "
        f"--numberOfProcessors {spec.threads} "
        f"{bl} "
        f"--binSize 5 "
        f"--skipNonCoveredRegions "
        f"{extend} "
        f"{dup}"
    )
    run_cmd(cmd, log_file, spec.dry_run)


# ------------------------------------------------------------------ #
#  Peak calling                                                        #
# ------------------------------------------------------------------ #


def call_peaks(
    spec: JobSpec,
    sample_bam: Path,
    out_dir: Path,
    peak_name: str,
    log_file: Path,
    input_bam: Path | None = None,
    paired: bool = True,
) -> None:
    """macs3 callpeak.  Uses BAMPE for paired-end data, BAM for single-end.

    MACS3 keeps one read, or one pair, at each position (--keep-dup 1): it
    takes duplicates by their coordinates, and reads those samtools flagged.
    With --umi, it keeps them all (--keep-dup all) from BAMs without their
    duplicates by UMI, as MACS3 asks of duplicates another tool tells: the
    paired-end BAMs, from which samtools markdup removed them; copies of the
    single-end ones, in which it flagged them (``samtools view -F 0x400``),
    removed once the peaks are called.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    copies: list[Path] = []
    if spec.umi and not paired:
        sample_bam = _without_duplicates(spec, sample_bam, log_file)
        copies.append(sample_bam)
        if input_bam:
            input_bam = _without_duplicates(spec, input_bam, log_file)
            copies.append(input_bam)
    ctrl = f"-c {input_bam} " if input_bam else ""
    fmt = "BAMPE" if paired else "BAM"
    keep = "--keep-dup all " if spec.umi else ""
    cmd = (
        f"macs3 callpeak "
        f"-t {sample_bam} "
        f"{ctrl}"
        f"--format {fmt} "
        f"--gsize {spec.gsize} "
        f"{keep}"
        f"--outdir {out_dir} "
        f"--name {peak_name}"
    )
    run_cmd(cmd, log_file, spec.dry_run)
    if copies:
        run_cmd(f"rm -f {' '.join(str(copy) for copy in copies)}", log_file, spec.dry_run)


def _without_duplicates(spec: JobSpec, bam: Path, log_file: Path) -> Path:
    """A copy of a BAM without the reads flagged as duplicates (0x400),
    beside it: ``<name>.nodup.bam``."""
    copy = bam.with_suffix(".nodup.bam")
    run_cmd(f"samtools view -@ {spec.threads} -b -F 0x400 -o {copy} {bam}", log_file, spec.dry_run)
    return copy


# ------------------------------------------------------------------ #
#  Spikein calibration                                                 #
# ------------------------------------------------------------------ #


def _count_paired_reads(bam: Path) -> int:
    """Return the 'paired in sequencing' count from samtools flagstat."""
    result = subprocess.run(
        f"samtools flagstat {bam}",
        shell=True,
        capture_output=True,
        text=True,
        check=True,
    )
    for line in result.stdout.splitlines():
        if "paired in sequencing" in line:
            return int(line.split()[0])
    return 0


def compute_scaling_factor(
    spec: JobSpec,
    paths: RunPaths,
    log_file: Path,
) -> float:
    """Compute spikein-based ORI scaling factor and write stats file.

    Returns 1.0 in dry-run mode (no BAMs to read).
    """
    if spec.dry_run:
        return 1.0

    n_sample_genome = _count_paired_reads(
        paths.sample_non_aligned_calibration_aligned_genome_filtered
    )
    n_input_genome = _count_paired_reads(
        paths.input_non_aligned_calibration_aligned_genome_filtered
    )
    n_sample_spikein = _count_paired_reads(
        paths.sample_non_aligned_genome_aligned_calibration_filtered
    )
    n_input_spikein = _count_paired_reads(
        paths.input_non_aligned_genome_aligned_calibration_filtered
    )

    ori = (n_sample_genome / n_sample_spikein) / (n_input_genome / n_input_spikein)
    scaling_factor = ori / (n_sample_genome / 1_000_000)

    paths.statfile.parent.mkdir(parents=True, exist_ok=True)
    with open(paths.statfile, "w") as fh:
        fh.write(f"{spec.sample_base}_{spec.genome_base}_filtered\t{n_sample_genome}\n")
        fh.write(f"{spec.input_base}_{spec.genome_base}_filtered\t{n_input_genome}\n")
        fh.write(f"{spec.sample_base}_{spec.spikein_base}_filtered\t{n_sample_spikein}\n")
        fh.write(f"{spec.input_base}_{spec.spikein_base}_filtered\t{n_input_spikein}\n")
        fh.write(f"ORI\t{ori}\n")
        fh.write(f"Scaling\t{scaling_factor}\n")

    logger.info("Scaling factor for %s: %.6f (ORI=%.4f)", spec.sample_base, scaling_factor, ori)
    return scaling_factor
