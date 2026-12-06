"""The statistics a run keeps, under the sample's name (CONVENTIONS.md § 12).

At the end of a run, beside its outputs, in ``stats/<sample>/`` (and
``stats/<input>/`` for a ChIP-seq input):

- ``<name>.flagstat.txt``: ``samtools flagstat`` of the alignments, before
  filtering: the reads, and how many mapped;
- ``<name>.stats.txt``: ``samtools stats`` of the filtered BAM: the reads kept,
  their duplicates and their fragment sizes;
- ``<name>.markdup.txt``: ``samtools markdup``'s statistics, written while the
  BAM was filtered;
- ``<name>.counts.txt``: tinymapper's own counts, a name and a number per line:
  the reads in peaks (ChIP-seq, ATAC-seq), the reads on each strand (RNA-seq);
- ``<name>.Log.final.out``: STAR's log (RNA-seq).

MultiQC's samtools and STAR modules read them, and name their rows after the
sample, as the report's own MultiQC file does. MultiQC's MACS2 module names
its row after the ``# name =`` line of MACS3's ``_peaks.xls``, which is the
peaks' name (``<sample>_genome-<genome>_<hash>``): the run writes the sample's
name on that line, and leaves the peaks' files as they are. Hi-C runs keep
none of these: hicstuff's report covers them.
"""

from __future__ import annotations

import logging
import shlex
import shutil
import subprocess
from pathlib import Path

from tinymapper._paths import RunPaths
from tinymapper._shell import run_cmd
from tinymapper.models import JobSpec, TinyMapperMode

logger = logging.getLogger(__name__)

#: Reads that a count leaves out: unmapped (0x4), secondary (0x100) and
#: supplementary (0x800) alignments.
_NOT_PRIMARY = 0x904
#: Reads flagged as duplicates (0x400), which the tracks leave out.
_DUPLICATE = 0x400
#: The reads of the forward and the reverse strand tracks of an RNA-seq run,
#: as deepTools' --filterRNAstrand keeps them (dUTP libraries): of a pair, read
#: 2 on the forward strand and read 1 whose mate is (forward), or their
#: opposites (reverse); a single read on the reverse strand (forward), or on
#: the forward one (reverse). A samtools expression (samtools view -e).
_RNA_STRAND = {
    "forward": "(flag & 1 && ((flag & 144) == 128 || (flag & 96) == 64))"
    " || (!(flag & 1) && (flag & 16))",
    "reverse": "(flag & 1 && ((flag & 144) == 144 || (flag & 96) == 96))"
    " || (!(flag & 1) && !(flag & 16))",
}


def peak_name(spec: JobSpec) -> str:
    """The name macs3 gives the sample's peaks (``--name``)."""
    if spec.mode == TinyMapperMode.chip and spec.do_input:
        return f"{spec.sample_base}_vs-{spec.input_base}_genome-{spec.genome_base}_{spec.hash}"
    return f"{spec.sample_base}_genome-{spec.genome_base}_{spec.hash}"


def peaks_file(spec: JobSpec, suffix: str = "narrowPeak") -> Path:
    """The sample's peaks, as macs3 writes them: ``_peaks.narrowPeak``, or the
    file of another suffix (``xls``)."""
    return spec.output / "peaks" / spec.sample_base / f"{peak_name(spec)}_peaks.{suffix}"


def name_peaks(spec: JobSpec) -> None:
    """Write the sample's name on the ``# name =`` line of MACS3's
    ``_peaks.xls``, where MultiQC's MACS2 module reads the name of its row.
    The rest of the file, and its name, stay."""
    xls = peaks_file(spec, "xls")
    if spec.dry_run or not xls.is_file():
        return
    old = f"# name = {peak_name(spec)}\n"
    new = f"# name = {spec.sample_base}\n"
    lines = xls.read_text(encoding="utf-8").splitlines(keepends=True)
    for index, line in enumerate(lines):
        if not line.startswith("#"):
            return
        if line == old:
            lines[index] = new
            xls.write_text("".join(lines), encoding="utf-8")
            return


def aligned(spec: JobSpec, paths: RunPaths, *, of_input: bool = False) -> Path:
    """The alignments of the sample (or the input) to the genome, before filtering."""
    if of_input:
        return paths.input_aligned_genome
    if spec.mode == TinyMapperMode.rna:
        return paths.sample_aligned_genome_bam
    return paths.sample_aligned_genome


def kept(spec: JobSpec, paths: RunPaths, *, of_input: bool = False) -> Path:
    """The filtered BAM of the sample (or the input), which the tracks and the
    peaks are made from."""
    if spec.do_calibration:
        if of_input:
            return paths.input_non_aligned_calibration_aligned_genome_filtered
        return paths.sample_non_aligned_calibration_aligned_genome_filtered
    if of_input:
        return paths.input_aligned_genome_filtered
    return paths.sample_aligned_genome_filtered


def _excluded(spec: JobSpec) -> int:
    """The flags a count leaves out: the tracks' reads are counted."""
    return _NOT_PRIMARY | (0 if spec.keep_duplicates else _DUPLICATE)


def _count(cmd: str) -> int:
    """The number that a command prints."""
    logger.info("[EXEC] %s", cmd)
    result = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
    return int(result.stdout.strip() or 0)


def write_statistics(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Keep the run's statistics under the sample's name (see the module)."""
    if spec.mode == TinyMapperMode.hic:
        return
    logger.info("Writing the run's statistics in %s", paths.outdir / "stats")
    names = [(spec.sample_base, False)]
    if spec.do_input and spec.mode == TinyMapperMode.chip:
        names.append((spec.input_base, True))
    threads = f"-@ {spec.threads}"
    for name, of_input in names:
        flagstat = paths.stats_file(name, "flagstat")
        flagstat.parent.mkdir(parents=True, exist_ok=True)
        source = aligned(spec, paths, of_input=of_input)
        run_cmd(f"samtools flagstat {threads} {source} > {flagstat}", log_file, spec.dry_run)
        bam = kept(spec, paths, of_input=of_input)
        stats = paths.stats_file(name, "stats")
        run_cmd(f"samtools stats {threads} {bam} > {stats}", log_file, spec.dry_run)
        running = paths.markdup_running(name)
        if running.exists():
            shutil.move(running, paths.stats_file(name, "markdup"))
    _write_counts(spec, paths)
    if spec.do_peaks:
        name_peaks(spec)
    star_log = Path(f"{paths.sample_aligned_genome_bam}.Log.final.out")
    if spec.mode == TinyMapperMode.rna and star_log.exists():
        # MultiQC's STAR module names a row after its file.
        shutil.move(star_log, paths.stats_file(spec.sample_base, "star"))


def _write_counts(spec: JobSpec, paths: RunPaths) -> None:
    """``<sample>.counts.txt``: the reads in peaks, or on each strand."""
    bam = kept(spec, paths)
    excluded = _excluded(spec)
    commands: dict[str, str] = {}
    if spec.do_peaks:
        peaks = peaks_file(spec)
        commands["reads_counted"] = f"samtools view -c -F {excluded:#x} {bam}"
        commands["reads_in_peaks"] = f"samtools view -c -F {excluded:#x} -L {peaks} {bam}"
    elif spec.mode == TinyMapperMode.rna:
        for strand, expression in _RNA_STRAND.items():
            commands[strand] = (
                f"samtools view -c -F {excluded:#x} -e {shlex.quote(expression)} {bam}"
            )
    if not commands:
        return
    if spec.dry_run:
        for cmd in commands.values():
            logger.info("[EXEC] %s", cmd)
        return
    counts = {key: _count(cmd) for key, cmd in commands.items()}
    path = paths.stats_file(spec.sample_base, "counts")
    path.write_text("".join(f"{key}\t{value}\n" for key, value in counts.items()))
