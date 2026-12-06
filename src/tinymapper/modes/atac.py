"""ATAC-seq mode: bwa-mem2 → samtools → bamCoverage → macs3.

ATAC-seq uses the same pipeline as ChIP-seq (bwa-mem2, duplicate marking,
CPM tracks, macs3 peaks) and supports both paired-end and single-end reads.
Input and calibration controls are not used in ATAC-seq.
"""

from __future__ import annotations

import logging
from pathlib import Path

from tinymapper._common import (
    align_bwamem2_paired,
    align_bwamem2_se,
    bam_coverage_cpm,
    call_peaks,
    filter_bam_paired,
    filter_bam_single,
)
from tinymapper._paths import RunPaths
from tinymapper.models import JobSpec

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
    """Execute the ATAC-seq pipeline (paired-end or single-end)."""
    paired = sample_r2 is not None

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
    else:
        align_bwamem2_se(
            spec,
            spec.genome,
            sample_r1,
            paths.sample_aligned_genome,
            log_file,
        )

    logger.info("Filtering sample BAM")
    if paired:
        filter_bam_paired(
            spec,
            paths.sample_aligned_genome,
            paths.sample_aligned_genome_filtered,
            log_file,
            markdup_stats=paths.markdup_running(spec.sample_base),
        )
    else:
        filter_bam_single(
            spec,
            paths.sample_aligned_genome,
            paths.sample_aligned_genome_filtered,
            log_file,
            markdup_stats=paths.markdup_running(spec.sample_base),
        )

    logger.info("Generating CPM track for sample")
    bam_coverage_cpm(
        spec,
        paths.sample_aligned_genome_filtered,
        paths.sample_raw_track,
        log_file,
        extend_reads=True if paired else spec.extend_reads_len,
    )

    logger.info("Calling peaks")
    out_dir = spec.output / "peaks" / spec.sample_base
    peak_name = f"{spec.sample_base}_genome-{spec.genome_base}_{spec.hash}"
    call_peaks(
        spec,
        paths.sample_aligned_genome_filtered,
        out_dir,
        peak_name,
        log_file,
        paired=paired,
    )
