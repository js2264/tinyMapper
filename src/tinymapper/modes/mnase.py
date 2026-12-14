"""MNase-seq mode: bwa-mem2 → samtools → [fragment-size filter] → bamCoverage → hicstuff.

Paired-end pipeline:
  1. bwa-mem2 paired-end alignment
  2. samtools fixmate → markdup → filter → BAM
  3. Filter BAM by insert size (MNASE_MIN–MNASE_MAX bp, both included)
  4. Generate 40 bp-resized BAM: the central 40 bp of each fragment
  5. bamCoverage: size-filtered CPM, nucleosome-positioning (--MNase), coverage
  6. hicstuff nucleosomes: the nucleosomes called, and their positions track

Single-end pipeline (fragment size is unknown):
  1. bwa-mem2 single-end alignment
  2. samtools sort → filter → markdup (flag only) → BAM
  3. bamCoverage: standard CPM track only
"""

from __future__ import annotations

import logging
from pathlib import Path

from tinymapper._common import (
    align_bwamem2_paired,
    align_bwamem2_se,
    bam_coverage_cpm,
    filter_bam_paired,
    filter_bam_single,
)
from tinymapper._paths import RunPaths
from tinymapper._shell import run_cmd
from tinymapper.models import JobSpec
from tinymapper.modes.hic import require_nucleosomes

logger = logging.getLogger(__name__)


def run(
    spec: JobSpec,
    paths: RunPaths,
    sample_r1: Path,
    sample_r2: Path | None,
    input_r1: Path | None,
    input_r2: Path | None,
    log_file: Path,
) -> None:
    """Execute the MNase-seq pipeline (paired-end or single-end)."""
    paired = sample_r2 is not None

    if paired:
        require_nucleosomes(spec, NUCLEOSOMES)
    logger.info("Mapping sample reads to reference genome with bwa-mem2")
    if paired:
        align_bwamem2_paired(
            spec,
            spec.genome,
            sample_r1,
            sample_r2,  # type: ignore[arg-type]
            paths.sample_aligned_genome,
            paths.sample_non_aligned_genome,
            log_file,
        )
        logger.info("Filtering sample BAM")
        filter_bam_paired(
            spec,
            paths.sample_aligned_genome,
            paths.sample_aligned_genome_filtered,
            log_file,
            markdup_stats=paths.markdup_running(spec.sample_base),
        )
        _filter_by_size(spec, paths, log_file)
        _generate_40bp_bam(spec, paths, log_file)
        _mnase_tracks(spec, paths, log_file)
        _nucleosomes(spec, paths, log_file)
    else:
        align_bwamem2_se(
            spec,
            spec.genome,
            sample_r1,
            paths.sample_aligned_genome,
            log_file,
        )
        logger.info("Filtering sample BAM (single-end)")
        filter_bam_single(
            spec,
            paths.sample_aligned_genome,
            paths.sample_aligned_genome_filtered,
            log_file,
            markdup_stats=paths.markdup_running(spec.sample_base),
        )
        logger.info(
            "Single-end MNase: skipping fragment-size filter and nucleosome tracks; "
            "generating standard CPM track only"
        )
        bam_coverage_cpm(
            spec,
            paths.sample_aligned_genome_filtered,
            paths.sample_raw_track,
            log_file,
            extend_reads=spec.extend_reads_len,
        )


#: What hicstuff nucleosomes does for a run, which needs hicstuff 4.3.0.
NUCLEOSOMES = "call the nucleosomes of an MNase-seq run"

#: The central 40 bp of each fragment, as one record per mate: from the
#: fragment's start (POS of the mate whose TLEN is positive, PNEXT of the
#: other), its 11 mandatory columns alone, as fixmate's MC and MQ tags would
#: be stale.
_CENTRAL_40BP = (
    r"""BEGIN { FS = OFS = "\t" } /^@/ { print; next } """
    r"""{ size = $9 < 0 ? -$9 : $9; start = $9 > 0 ? $4 : $8; """
    r"""pos = start + int((size - 40) / 2); """
    r"""print $1, $2, $3, pos, $5, "40M", $7, pos, ($9 > 0 ? 40 : -40), "*", "*" }"""
)


# ------------------------------------------------------------------ #
#  Private helpers                                                     #
# ------------------------------------------------------------------ #


def _filter_by_size(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Keep only reads with insert size in [MNASE_MIN, MNASE_MAX], both included."""
    min_sz = spec.mnase_min_size
    max_sz = spec.mnase_max_size
    logger.info("Filtering BAM by fragment size (%s–%s bp)", min_sz, max_sz)

    in_bam = paths.sample_aligned_genome_filtered
    out_bam = paths.sample_aligned_genome_filtered_readsize
    out_bam.parent.mkdir(parents=True, exist_ok=True)

    cmd = (
        f"samtools view -@ {spec.threads} -h {in_bam} "
        f"| mawk '/^@/ || (sqrt(($9^2)) >= {min_sz} && sqrt(($9^2)) <= {max_sz})' "
        f"| samtools view -b - > {out_bam}"
    )
    run_cmd(cmd, log_file, spec.dry_run)
    run_cmd(f"samtools index -@ {spec.threads} {out_bam}", log_file, spec.dry_run)


def _generate_40bp_bam(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Resize fragments to their central 40 bp: both mates of a fragment, at
    40 bp from the base int((|TLEN| - 40) / 2) after its start (40M, TLEN
    ±40, the mate at the same position), without their bases."""
    logger.info("Generating 40 bp-resized BAM")
    so = spec.samtools_thread_opts
    in_bam = paths.sample_aligned_genome_filtered_readsize
    out_bam = paths.sample_aligned_genome_filtered_readsize40
    out_bam.parent.mkdir(parents=True, exist_ok=True)

    cmd = (
        f"samtools view -@ {spec.threads} -h {in_bam} "
        f"| mawk '{_CENTRAL_40BP}' "
        f"| samtools view -b - "
        f"| samtools sort {so} --write-index -l 9 "
        f"-T {out_bam}_resized_sorting -o {out_bam}"
    )
    run_cmd(cmd, log_file, spec.dry_run)


def _mnase_tracks(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Generate size-filtered CPM, nucleosome-positioning and coverage tracks."""
    bam = paths.sample_aligned_genome_filtered_readsize

    logger.info("Generating size-filtered CPM track")
    bam_coverage_cpm(spec, bam, paths.sample_readsize_track, log_file)

    logger.info("Generating nucleosome-positioning track (--MNase)")
    bam_coverage_cpm(
        spec,
        bam,
        paths.sample_nucpos_track,
        log_file,
        extra_flags="--smoothLength 10 --MNase",
    )

    # deepTools counts, for each read, a window of the read's length centred
    # on its fragment's centre (deepTools 3.5.5 and 4.1 alike)
    logger.info("Generating nucleosome-coverage track (--centerReads)")
    bam_coverage_cpm(
        spec,
        bam,
        paths.sample_nuccov_track,
        log_file,
        extra_flags="--centerReads",
    )


def _nucleosomes(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Call the nucleosomes of the fragments of the size window, with
    hicstuff nucleosomes, which also writes their positions track: each dyad
    spread over 40 bp, in CPM, renamed as tinymapper names its CPM tracks."""
    calls = paths.sample_nucleosome_calls
    prefix = calls.name.removesuffix(".nucleosomes.bed")
    logger.info("Calling the nucleosomes (hicstuff nucleosomes)")
    calls.parent.mkdir(parents=True, exist_ok=True)
    run_cmd(
        f"hicstuff nucleosomes --bam {paths.sample_aligned_genome_filtered_readsize} "
        f"--fragment-sizes {spec.mnase_min_size},{spec.mnase_max_size} "
        f"-o {calls.parent} -P {prefix} --force",
        log_file,
        spec.dry_run,
    )
    run_cmd(
        f"mv {calls.parent / f'{prefix}.nucleosome_positions.bw'} "
        f"{paths.sample_nucleosome_positions_track}",
        log_file,
        spec.dry_run,
    )
