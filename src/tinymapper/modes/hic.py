"""Hi-C mode: delegates to ``hicstuff pipeline``, then generates tracks.

Pipeline:
  1. Copy genome FASTA + its aligner's index to tmp/ (hicstuff needs them co-located)
  2. Run ``hicstuff pipeline`` (alignment + pairing + matrix generation)
  3. Compute distance law file (``hicstuff distancelaw``)
  4. Write hicstuff's report under the sample's name (``hicstuff report``)
  5. Merge fwd+rev BAMs → sort → markdup → bedtools genomecov → bedGraphToBigWig
  6. Generate .hic file with juicer_tools (optional, skipped if not installed)
  7. Rename / move output files to canonical paths
  8. Clean up tmp artefacts

hicstuff aligns with bowtie2, unless its options say otherwise: its mapping
mode 5spm, the default, aligns with bwa (``bwa mem -5SPM``). Its temporary
files go to a directory of the run's own, ``tmp/<sample>^<hash>/``, which the
run removes at its end (unless --keepIntermediate): with 5spm, it holds the
bwa index that hicstuff builds for a genome without one.
"""

from __future__ import annotations

import logging
import re
import shlex
import shutil
import subprocess
from pathlib import Path

from tinymapper._paths import RunPaths
from tinymapper._shell import run_cmd
from tinymapper.models import JobSpec

logger = logging.getLogger(__name__)

#: The index files of bowtie2 and of bwa, after their prefix.
BOWTIE2_INDEX = (".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2")
BWA_INDEX = (".amb", ".ann", ".bwt", ".pac", ".sa")
#: The files of a report, after the sample's name (chromokit's report kit).
REPORT_FILES = ("report.txt", "report.html", "report_mqc.yaml")
#: The first hicstuff that maps in mode 5spm (bwa mem -5SPM), tinymapper's
#: default, and writes its report under another prefix (hicstuff report).
HICSTUFF_5SPM = (4, 1, 0)


def _option(tokens: list[str], *names: str) -> str | None:
    """The value of the last of the options *names* among *tokens*."""
    value = None
    for index, token in enumerate(tokens):
        for name in names:
            if token == name and index + 1 < len(tokens):
                value = tokens[index + 1]
            elif name.startswith("--") and token.startswith(f"{name}="):
                value = token.split("=", 1)[1]
    return value


def hicstuff_mapping(hicstuff_opts: str) -> str:
    """The mapping mode of ``hicstuff pipeline`` with these options: its
    --mapping, else normal (hicstuff's default)."""
    mapping = _option(shlex.split(hicstuff_opts), "--mapping", "-m")
    return mapping.lower() if mapping else "normal"


def hicstuff_balancing(hicstuff_opts: str, balance_opts: str) -> str:
    """The option of ``hicstuff pipeline`` that gives --balance's arguments to
    ``cooler balance``, ready for its command line: ``--balancing-args``.
    Nothing when --balance is empty (cooler balance's defaults), or when the
    --hicstuff options give their own, which win."""
    if not balance_opts.strip():
        return ""
    if _option(shlex.split(hicstuff_opts), "--balancing-args", "-B") is not None:
        logger.warning(
            "--hicstuff gives hicstuff its own --balancing-args: --balance is not used (%s)",
            balance_opts,
        )
        return ""
    return f"--balancing-args {shlex.quote(balance_opts)} "


def hicstuff_aligner(hicstuff_opts: str) -> str:
    """The aligner that ``hicstuff pipeline`` runs with these options: bwa in
    mapping mode 5spm, else its --aligner, else bowtie2 (hicstuff's default)."""
    if hicstuff_mapping(hicstuff_opts) == "5spm":
        return "bwa"
    aligner = _option(shlex.split(hicstuff_opts), "--aligner", "-a")
    return aligner.lower() if aligner else "bowtie2"


def hicstuff_version() -> tuple[int, ...] | None:
    """The version of the hicstuff on the PATH, or None if it does not tell."""
    try:
        result = subprocess.run(
            ["hicstuff", "--version"], capture_output=True, text=True, check=True, timeout=300
        )
    except (OSError, subprocess.SubprocessError):
        return None
    found = re.search(r"(\d+)\.(\d+)\.(\d+)", result.stdout + result.stderr)
    return tuple(int(part) for part in found.groups()) if found else None


def check_hicstuff(spec: JobSpec) -> None:
    """Refuse to map in mode 5spm, the default, with a hicstuff that cannot:
    one older than 4.1.0. A dry run, which runs no hicstuff, is not checked."""
    if spec.dry_run or hicstuff_mapping(spec.hicstuff_opts) != "5spm":
        return
    version = hicstuff_version()
    if version is None or version >= HICSTUFF_5SPM:
        return
    found = ".".join(str(part) for part in version)
    raise RuntimeError(
        f"hicstuff {found} cannot map with --mapping 5spm, tinymapper's default since "
        "0.15.0: it needs hicstuff 4.1.0 or newer. Upgrade hicstuff, or map with bowtie2 "
        "as before: --hicstuff '--mapping iterative --duplicates --filter --plot --no-cleanup'"
    )


def bwa_index_prefix(genome: str) -> Path | None:
    """The prefix of the genome's bwa index (``bwa index <genome>.fa``), or None
    if it has none. A bwa-mem2 index is not one: bwa cannot read it."""
    for prefix in (Path(f"{genome}.fa"), Path(genome)):
        if all(Path(f"{prefix}{suffix}").is_file() for suffix in BWA_INDEX):
            return prefix
    return None


def run(
    spec: JobSpec,
    paths: RunPaths,
    sample_r1: Path,
    sample_r2: Path,
    input_r1: Path | None,
    input_r2: Path | None,
    log_file: Path,
) -> None:
    """Execute the HiC pipeline via hicstuff."""
    _setup_tmp_genome(spec, paths, log_file)
    _run_hicstuff(spec, paths, sample_r1, sample_r2, log_file)
    _distance_law(spec, paths, log_file)
    _hicstuff_report(spec, paths, log_file)
    _coverage_track(spec, paths, log_file)
    _hic_file(spec, paths, log_file)
    _move_outputs(spec, paths, log_file)
    _cleanup_tmp(spec, paths, log_file)


# ------------------------------------------------------------------ #
#  Private helpers                                                     #
# ------------------------------------------------------------------ #


def _setup_tmp_genome(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Copy genome FASTA + the index of hicstuff's aligner to tmp/ for hicstuff.

    bowtie2's index, when hicstuff aligns with bowtie2, is required (the
    runner checks it). bwa's is copied when the genome has one; otherwise
    hicstuff builds a temporary one for the run.
    """
    logger.info("Copying genome index files for hicstuff into tmp/")
    paths.hic_tmp_dir.mkdir(parents=True, exist_ok=True)
    genome_base = Path(spec.genome)
    fasta_src = Path(str(genome_base) + ".fa")

    run_cmd(f"cp {fasta_src} {paths.hic_genome_fasta}", log_file, spec.dry_run)
    aligner = hicstuff_aligner(spec.hicstuff_opts)
    if aligner == "bowtie2":
        sources = [Path(str(genome_base) + ext) for ext in BOWTIE2_INDEX]
        suffixes = BOWTIE2_INDEX
    elif aligner == "bwa" and (prefix := bwa_index_prefix(spec.genome)) is not None:
        sources = [Path(f"{prefix}{ext}") for ext in BWA_INDEX]
        suffixes = BWA_INDEX
    else:
        if aligner == "bwa":
            logger.info(
                "No bwa index beside %s (bwa index %s makes one): hicstuff builds a "
                "temporary one for this run",
                fasta_src,
                fasta_src,
            )
        return
    for src, ext in zip(sources, suffixes, strict=True):
        dst = Path(str(paths.hic_genome_fasta) + ext)
        run_cmd(f"cp {src} {dst}", log_file, spec.dry_run)


def _run_hicstuff(
    spec: JobSpec,
    paths: RunPaths,
    r1: Path,
    r2: Path,
    log_file: Path,
) -> None:
    """Run hicstuff pipeline."""
    prefix = f"{spec.sample_base}^{spec.hash}"
    logger.info("Running hicstuff pipeline")
    cmd = (
        f"hicstuff pipeline "
        f"--threads {spec.threads} "
        f"--enzyme {spec.restriction} "
        f"--outdir {spec.output} "
        f"--prefix {prefix} "
        f"--tmpdir {paths.hicstuff_tmp_dir} "
        f"{spec.hicstuff_opts} "
        f"{hicstuff_balancing(spec.hicstuff_opts, spec.balance_opts)}"
        f"--force "
        f"--no-cleanup "
        f"--binning {spec.binning} "
        f"--exclude Mito,chrM,MT "
        f"--genome {paths.hic_genome_fasta} "
        f"{r1} {r2}"
    )
    run_cmd(cmd, log_file, spec.dry_run)


def _distance_law(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Generate distance-law (P(s)) plot + TSV."""
    logger.info("Generating distance law file")
    prefix = f"{spec.sample_base}^{spec.hash}"
    opts = spec.hicstuff_opts

    # Determine which pairs file hicstuff produced
    if "--duplicates" in opts or " -d" in opts:
        pairs = spec.output / f"{prefix}.valid_idx_pcrfree.pairs.gz"
    elif "--filter" in opts or " -f" in opts:
        pairs = spec.output / f"{prefix}.valid_idx_filtered.pairs.gz"
    else:
        pairs = spec.output / f"{prefix}.valid_idx.pairs.gz"

    ps_pdf = spec.output / f"{prefix}.ps.pdf"
    ps_tsv = spec.output / f"{prefix}.ps.tsv"
    cmd = f"hicstuff distancelaw --average -o {ps_pdf} -O {ps_tsv} --pairs {pairs}"
    # Non-fatal: continue if this step fails
    if spec.dry_run:
        run_cmd(cmd, log_file, spec.dry_run)
    else:
        logger.info("[EXEC] %s", cmd)
        try:
            subprocess.run(cmd, shell=True, check=True)
        except subprocess.CalledProcessError:
            logger.warning("hicstuff distancelaw failed — continuing without it")


def _hicstuff_logs(spec: JobSpec) -> list[Path]:
    """This run's hicstuff logs, oldest first: <prefix>.hicstuff_<date>.log."""
    prefix = f"{spec.sample_base}^{spec.hash}"
    return sorted(spec.output.glob(f"{glob_escape(prefix)}.hicstuff_*.log"))


def glob_escape(text: str) -> str:
    """*text*, with the characters a glob pattern reads escaped."""
    return "".join(f"[{char}]" if char in "*?[" else char for char in text)


def _hicstuff_report(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Write hicstuff's report of the run under the sample's name.

    hicstuff names its outputs, and its pipeline's report, after the prefix it
    is given, ``<sample>^<hash>``: the hash keeps two runs of a sample apart in
    one output directory. ``hicstuff report --prefix <sample>`` writes the
    report again, under the sample's name alone, in ``matrices/<sample>/``:
    its MultiQC row is then the sample's, as tinymapper's own is. The
    pipeline's report, under ``<sample>^<hash>``, goes. Needs hicstuff 4.1.0
    or newer; without it, the run goes on without hicstuff's report.
    """
    prefix = f"{spec.sample_base}^{spec.hash}"
    logs = _hicstuff_logs(spec)
    hicstuff_log = logs[-1] if logs else spec.output / f"{prefix}.hicstuff_<date>.log"
    outdir = paths.hicstuff_report_dir
    cmd = (
        f"hicstuff report {shlex.quote(str(spec.output))} "
        f"--log {shlex.quote(str(hicstuff_log))} "
        f"--prefix {shlex.quote(spec.sample_base)} "
        f"--outdir {shlex.quote(str(outdir))} --force"
    )
    logger.info("Writing hicstuff's report of %s", spec.sample_base)
    if spec.dry_run:
        run_cmd(cmd, log_file, spec.dry_run)
        return
    outdir.mkdir(parents=True, exist_ok=True)
    try:
        run_cmd(cmd, log_file, spec.dry_run)
    except subprocess.CalledProcessError:
        logger.warning(
            "hicstuff report failed (it needs hicstuff 4.1.0 or newer): "
            "continuing without hicstuff's report"
        )
        return
    for name in REPORT_FILES:
        (spec.output / f"{prefix}.{name}").unlink(missing_ok=True)


def _coverage_track(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Merge fwd+rev BAMs → CPM BigWig track."""
    logger.info("Computing HiC coverage track")
    prefix = f"{spec.sample_base}^{spec.hash}"
    tmp = paths.hic_tmp_dir
    genome_sizes = Path(spec.genome + ".chrom.sizes")

    fwd_bam = paths.hicstuff_tmp_dir / f"{prefix}.for.bam"
    rev_bam = paths.hicstuff_tmp_dir / f"{prefix}.rev.bam"
    merged_bam = tmp / f"{prefix}.bam"
    sorted_bam = tmp / f"{prefix}.sorted.bam"
    bedgraph = tmp / f"{prefix}.bg"

    run_cmd(
        f"samtools merge -@ {spec.threads} {merged_bam} {fwd_bam} {rev_bam}",
        log_file,
        spec.dry_run,
    )
    run_cmd(
        f"samtools sort -@ {spec.threads} -T {tmp}/{prefix}_sorting {merged_bam} "
        f"| samtools markdup -@ {spec.threads} -r - - > {sorted_bam}",
        log_file,
        spec.dry_run,
    )

    if not spec.dry_run:
        result = subprocess.run(
            f"samtools stats {sorted_bam} | grep ^SN | grep 'reads mapped:' | cut -f 3",
            shell=True,
            capture_output=True,
            text=True,
            check=True,
        )
        mapped = int(result.stdout.strip())
        cov = 1_000_000 / mapped
    else:
        cov = 1.0

    run_cmd(
        f"bedtools genomecov -bg -scale {cov} -ibam {sorted_bam} | bedtools sort -i - > {bedgraph}",
        log_file,
        spec.dry_run,
    )
    paths.sample_raw_track.parent.mkdir(parents=True, exist_ok=True)
    run_cmd(
        f"bedGraphToBigWig {bedgraph} {genome_sizes} {paths.sample_raw_track}",
        log_file,
        spec.dry_run,
    )


def _hic_file(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Generate .hic file with juicer_tools (optional)."""
    if not shutil.which("juicer_tools"):
        logger.warning("juicer_tools not found — skipping .hic file generation")
        return

    logger.info("Generating .hic file with juicer_tools")
    prefix = f"{spec.sample_base}^{spec.hash}"
    pcrfree = spec.output / f"{prefix}.valid_idx_pcrfree.pairs"
    chr_tsv = spec.output / f"{prefix}.chr.tsv"
    tmp1 = spec.output / "tmp" / f"{spec.hash}_tmp1"
    tmp2 = spec.output / "tmp" / f"{spec.hash}_tmp2"

    run_cmd(
        f"grep -v '^#' {pcrfree} "
        f"| sort -k2,2d -k4,4d "
        f"| sed -e '1 i\\## pairs format v1.0\\n#columns: readID chr1 position1 "
        f"chr2 position2 strand1 strand2' > {tmp1}",
        log_file,
        spec.dry_run,
    )
    run_cmd(
        f"sed '1d' {chr_tsv} | cut -f1,2 > {tmp2}",
        log_file,
        spec.dry_run,
    )
    run_cmd(
        f"juicer_tools pre -r {spec.binning} {tmp1} {paths.sample_hic} {tmp2}",
        log_file,
        spec.dry_run,
    )
    run_cmd(f"rm {tmp1} {tmp2}", log_file, spec.dry_run)


def _move_outputs(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Rename hicstuff output files to canonical tinyMapper paths."""
    prefix = f"{spec.sample_base}^{spec.hash}"
    opts = spec.hicstuff_opts
    base_rez = spec.hic_base_rez

    def _mv(src: Path, dst: Path) -> None:
        if src.exists():
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(src), dst)

    # .cool and .mcool: hicstuff 4 names the binned matrix <prefix>.cool,
    # hicstuff 3 <prefix>_<bin size>.cool
    _mv(spec.output / f"{prefix}_{base_rez}.cool", paths.sample_cool)
    _mv(spec.output / f"{prefix}.cool", paths.sample_cool)
    _mv(spec.output / f"{prefix}.mcool", paths.sample_mcool)

    # forward + reverse BAMs
    tmp_prefix = paths.hicstuff_tmp_dir / prefix
    _mv(Path(f"{tmp_prefix}.for.bam"), paths.sample_aligned_genome_fwd)
    _mv(Path(f"{tmp_prefix}.rev.bam"), paths.sample_aligned_genome_rev)

    # pairs file (which variant hicstuff produced)
    if "--duplicates" in opts or " -d" in opts:
        _mv(
            spec.output / f"{prefix}.valid_idx_pcrfree.pairs.gz",
            Path(str(paths.sample_pairs_valid_idx_pcrfree) + ".gz"),
        )
    elif "--filter" in opts or " -f" in opts:
        _mv(
            spec.output / f"{prefix}.valid_idx_filtered.pairs.gz",
            Path(str(paths.sample_pairs_valid_idx_filtered) + ".gz"),
        )
    else:
        _mv(
            spec.output / f"{prefix}.valid_idx.pairs.gz",
            Path(str(paths.sample_pairs_valid_idx) + ".gz"),
        )

    # frags + plots
    _mv(spec.output / f"{prefix}.frags.tsv", paths.sample_pairs_frags)
    _mv(spec.output / "plots" / f"{prefix}_event_distance.pdf", paths.sample_pairs_dist)
    _mv(spec.output / "plots" / f"{prefix}_frags_hist.pdf", paths.sample_pairs_hist)
    _mv(
        spec.output / "plots" / f"{prefix}_event_distribution.pdf",
        paths.sample_pairs_distr,
    )
    _mv(spec.output / f"{prefix}.ps.pdf", paths.sample_pairs_law)
    _mv(spec.output / f"{prefix}.ps.tsv", paths.sample_pairs_law_tsv)


def _cleanup_tmp(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Remove hicstuff intermediate files from the output root and tmp/."""
    logger.info("Cleaning up HiC temporary files")
    prefix = f"{spec.sample_base}^{spec.hash}"
    genome_fasta = paths.hic_genome_fasta

    for path in [
        genome_fasta,
        spec.output / f"{prefix}.hicstuff_0.log",
        spec.output / f"{prefix}.chr.tsv",
        spec.output / f"{prefix}.chr.tsv_filtered",
    ]:
        if path.exists():
            path.unlink(missing_ok=True)

    # bt2 and bwa index copies
    for ext in (*BOWTIE2_INDEX, *BWA_INDEX):
        idx = Path(str(genome_fasta) + ext)
        if idx.exists():
            idx.unlink(missing_ok=True)

    # Sorted / merged BAMs in tmp/
    for fname in [f"{prefix}.bam", f"{prefix}.sorted.bam", f"{prefix}.bg"]:
        p = paths.hic_tmp_dir / fname
        if p.exists():
            p.unlink(missing_ok=True)

    remove_hicstuff_tmp(spec, paths)


def remove_hicstuff_tmp(spec: JobSpec, paths: RunPaths) -> None:
    """Remove hicstuff's temporary directory of the run. With --keepIntermediate,
    keep its files, but not the bwa index hicstuff built or linked there for
    mapping mode 5spm: a copy of the genome's, as large as it, in a directory
    of its own."""
    tmp = paths.hicstuff_tmp_dir
    if spec.dry_run or not tmp.is_dir():
        return
    if not spec.keep_intermediate:
        shutil.rmtree(tmp, ignore_errors=True)
        return
    for child in tmp.iterdir():
        if child.is_dir() and not child.is_symlink():
            shutil.rmtree(child, ignore_errors=True)
