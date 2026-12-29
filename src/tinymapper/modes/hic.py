"""Hi-C mode, and Micro-C: delegates to ``hicstuff pipeline``, then generates tracks.

Pipeline:
  1. Copy genome FASTA + its aligner's index to tmp/ (hicstuff needs them co-located)
  2. Run ``hicstuff pipeline`` (alignment + pairing + matrix generation)
  3. Compute distance law file (``hicstuff distancelaw``)
  4. Write hicstuff's report under the sample's name (``hicstuff report``)
  5. Merge fwd+rev BAMs → sort → markdup → bedtools genomecov → bedGraphToBigWig
     (markdup by UMI with --umi)
  6. Generate .hic file with juicer_tools (optional, skipped if not installed)
  7. Rename / move output files to canonical paths
  8. Clean up tmp artefacts

hicstuff aligns with bowtie2, unless its options say otherwise: its mapping
mode 5spm, the default, aligns with bwa (``bwa mem -5SPM``). Its temporary
files go to a directory of the run's own, ``tmp/<sample>^<hash>/``, which the
run removes at its end (unless --keepIntermediate): with 5spm, it holds the
bwa index that hicstuff builds for a genome without one.

hicstuff is given the enzymes of --restriction, or none when it is left out:
hicstuff 4.2.0 and newer then infer them from the reads, and its report says
which it found.

A Micro-C library (mode MicroC, or HiC with ``--restriction mnase``) is
digested with MNase: hicstuff runs with ``--enzyme mnase``, and the default
``--hicstuff`` without ``--filter``, which hicstuff refuses with a restriction
that cuts at no site. hicstuff 4.3.0 and newer shift its map to the dyads of
its nucleosomes, 73 bp by default, and write the tracks and calls of its
nucleosomes, which the run moves to ``tracks/<sample>/``. tinymapper passes no
shift: hicstuff's default is the shift of the map and of the tracks.

With --umi, hicstuff is given --umi too (hicstuff 4.4.0 or newer): it
removes the PCR duplicates of the pairs by UMI, as samtools markdup removes
those of the coverage track.
"""

from __future__ import annotations

import logging
import os
import re
import shlex
import shutil
import subprocess
from pathlib import Path

from tinymapper._paths import RunPaths
from tinymapper._shell import run_cmd
from tinymapper.models import (
    HICSTUFF_OPTS,
    HICSTUFF_OPTS_NO_SITES,
    MICROC_ENZYME,
    JobSpec,
    cuts_at_no_site,
    option_value,
)

logger = logging.getLogger(__name__)

#: The index files of bowtie2 and of bwa, after their prefix.
BOWTIE2_INDEX = (".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2")
BWA_INDEX = (".amb", ".ann", ".bwt", ".pac", ".sa")
#: The files of a report, after the sample's name (chromokit's report kit).
REPORT_FILES = ("report.txt", "report.html", "report_mqc.yaml")
#: The first hicstuff that maps in mode 5spm (bwa mem -5SPM), tinymapper's
#: default, and writes its report under another prefix (hicstuff report).
HICSTUFF_5SPM = (4, 1, 0)
#: The first hicstuff that infers the enzymes of a run given no --enzyme from
#: its reads; an older one cuts the genome into chunks of 5000 bp instead.
HICSTUFF_INFERS_ENZYMES = (4, 2, 0)
#: The first hicstuff that shifts a Micro-C map by 73 bp by default, and
#: writes the tracks and calls of its nucleosomes (hicstuff nucleosomes): the
#: command tells it, which a hicstuff installed from its default branch has
#: before its version says so.
HICSTUFF_NUCLEOSOMES = (4, 3, 0)
#: The first hicstuff whose pipeline removes the PCR duplicates of the pairs
#: by UMI (--umi), which tinymapper's --umi gives it: its help tells it, which
#: a hicstuff installed from its default branch has before its version says so.
HICSTUFF_UMI = (4, 4, 0)
#: The nucleosome files hicstuff pipeline writes for a Micro-C run, after its
#: prefix, and the RunPaths they go to.
NUCLEOSOME_FILES = {
    "nucleosomes.bed": "sample_nucleosome_calls",
    "nucleosome_positions.bw": "sample_nucleosome_positions_track",
    "nucleosome_coverage.bw": "sample_nucleosome_coverage_track",
}
#: The orientation maps hicstuff pipeline writes beside the contact map
#: (hicstuff 4.3.0 or newer), after its prefix: the pairs of each orientation,
#: same strand (++ and --), inward (+-) and outward (-+), unbalanced.
ORIENTATION_MAPS = ("same_strand", "inward", "outward")
#: What hicstuff pipeline logs as it stops, given no --enzyme and --filter, when
#: no enzyme stands out in the reads (hicstuff 4.2.0 and newer).
NO_ENZYME = "none stands out in the reads"
#: hicstuff's reason to refuse --filter with a restriction that cuts at no site.
FILTER_NEEDS_SITES = (
    "Filtering 3C events (-f) needs restriction enzymes: MNase, DNase and chunk sizes cut at "
    "no site."
)


def _filters(hicstuff_opts: str) -> bool:
    """Whether hicstuff pipeline's options filter 3C events: --filter, -f."""
    return any(token in ("--filter", "-f") for token in shlex.split(hicstuff_opts))


def hicstuff_options(spec: JobSpec) -> str:
    """The options of ``hicstuff pipeline`` for a run: --hicstuff's, but the
    default without --filter for a restriction that cuts at no site (mnase,
    dnase or a chunk size, as a Micro-C run's), which hicstuff refuses (see
    check_hicstuff), as JobSpec makes it; and --umi with --umi, which removes
    the PCR duplicates by UMI, unless --hicstuff's own give it."""
    options = spec.hicstuff_opts
    if options == HICSTUFF_OPTS and cuts_at_no_site(spec.restriction):
        options = HICSTUFF_OPTS_NO_SITES
    if spec.umi and "--umi" not in shlex.split(options):
        options = f"{options} --umi"
    return options


def hicstuff_pairs(hicstuff_opts: str) -> str:
    """The final pairs of ``hicstuff pipeline`` with these options:
    valid_idx_pcrfree after --duplicates (-D) or --umi, which sets it, else
    valid_idx_filtered after --filter (-f), else valid_idx. hicstuff's -d is
    --distance-law."""
    tokens = shlex.split(hicstuff_opts)
    if "--duplicates" in tokens or "-D" in tokens or "--umi" in tokens:
        return "valid_idx_pcrfree"
    if "--filter" in tokens or "-f" in tokens:
        return "valid_idx_filtered"
    return "valid_idx"


def hicstuff_mapping(hicstuff_opts: str) -> str:
    """The mapping mode of ``hicstuff pipeline`` with these options: its
    --mapping, else normal (hicstuff's default)."""
    mapping = option_value(shlex.split(hicstuff_opts), "--mapping", "-m")
    return mapping.lower() if mapping else "normal"


def hicstuff_enzyme(spec: JobSpec) -> str | None:
    """The enzymes ``hicstuff pipeline`` is given for a run: --hicstuff's own
    --enzyme (-e), which wins, else --restriction; None when neither gives
    any, and hicstuff infers them from the reads."""
    given = option_value(shlex.split(spec.hicstuff_opts), "--enzyme", "-e")
    return given or spec.restriction or None


def hicstuff_balancing(hicstuff_opts: str, balance_opts: str) -> str:
    """The option of ``hicstuff pipeline`` that gives --balance's arguments to
    ``cooler balance``, ready for its command line: ``--balancing-args``.
    Nothing when --balance is empty (cooler balance's defaults), or when the
    --hicstuff options give their own, which win."""
    if not balance_opts.strip():
        return ""
    if option_value(shlex.split(hicstuff_opts), "--balancing-args", "-B") is not None:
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
    aligner = option_value(shlex.split(hicstuff_opts), "--aligner", "-a")
    return aligner.lower() if aligner else "bowtie2"


def hicstuff_aligner_program(hicstuff_opts: str) -> str | None:
    """The aligner that ``hicstuff pipeline`` runs from the PATH with these
    options, which a run's log names with its version: bowtie2 or minimap2,
    and bwa when hicstuff runs the bwa program (--aligner-backend binary, or
    auto outside mapping mode 5spm; $HICSTUFF_ALIGNER_BACKEND when the options
    give none, as for hicstuff). None when hicstuff may align in-process, with
    pybwa, which auto prefers in mapping mode 5spm, tinymapper's default:
    hicstuff's own log says which it ran."""
    aligner = hicstuff_aligner(hicstuff_opts)
    if aligner != "bwa":
        return aligner
    backend = (
        option_value(shlex.split(hicstuff_opts), "--aligner-backend")
        or os.environ.get("HICSTUFF_ALIGNER_BACKEND")
        or "auto"
    ).lower()
    if backend == "binary" or (backend == "auto" and hicstuff_mapping(hicstuff_opts) != "5spm"):
        return "bwa"
    return None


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


def hicstuff_nucleosomes() -> bool | None:
    """Whether the hicstuff on the PATH has the command nucleosomes, and
    with it the nucleosome shift and tracks of Micro-C runs (hicstuff 4.3.0 and
    newer); None if no hicstuff answers."""
    try:
        result = subprocess.run(
            ["hicstuff", "nucleosomes", "--help"], capture_output=True, text=True, timeout=300
        )
    except (OSError, subprocess.SubprocessError):
        return None
    return result.returncode == 0


#: An escape sequence of a terminal (ECMA-48 CSI): the colours and styles that
#: rich-click writes in hicstuff's help when FORCE_COLOR or TTY_COMPATIBLE is
#: set.
_ESCAPE = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]")


def hicstuff_umi() -> bool | None:
    """Whether the hicstuff on the PATH removes PCR duplicates by UMI: its
    pipeline's help has --umi, which hicstuff 4.4.0 added (HICSTUFF_UMI), and a
    hicstuff installed from its default branch has before its version says so
    (hicstuff 4.3.0 answers ``hicstuff pipeline --umi --help`` too). None if
    no hicstuff answers."""
    try:
        result = subprocess.run(
            ["hicstuff", "pipeline", "--help"], capture_output=True, text=True, timeout=300
        )
    except (OSError, subprocess.SubprocessError):
        return None
    if result.returncode != 0:
        return None
    text = _ESCAPE.sub("", result.stdout)
    return re.search(r"(?<![\w-])--umi(?![\w-])", text) is not None


def _no_nucleosomes(what: str) -> str:
    """Why a hicstuff without the command nucleosomes cannot do what."""
    version = hicstuff_version()
    found = ".".join(str(part) for part in version) if version else "on the PATH"
    needed = ".".join(str(part) for part in HICSTUFF_NUCLEOSOMES)
    return (
        f"hicstuff {found} cannot {what}: it has no command nucleosomes, which hicstuff "
        f"{needed} added. Upgrade hicstuff."
    )


def check_hicstuff(spec: JobSpec) -> None:
    """Refuse, before the run starts, what hicstuff pipeline would refuse or
    cannot do: --filter given in --hicstuff with a restriction that cuts at no
    site (mnase, dnase or a chunk size); a Micro-C run (mnase) with a hicstuff
    older than 4.3.0, which neither shifts its map by default nor writes its
    nucleosomes (it has no command nucleosomes); no enzyme, the default, with
    one older than 4.2.0, which would cut the genome into chunks instead of
    inferring the enzymes from the reads; mapping mode 5spm, the default, with
    one older than 4.1.0; --umi with one whose pipeline has no --umi (4.3.0 and
    older). A dry run, which runs no hicstuff, has its hicstuff not checked."""
    enzyme = hicstuff_enzyme(spec) or ""
    if cuts_at_no_site(enzyme) and _filters(hicstuff_options(spec)):
        raise RuntimeError(
            f"--hicstuff filters 3C events (--filter, -f), which hicstuff refuses with "
            f"--enzyme {enzyme}: {FILTER_NEEDS_SITES} Leave out --filter."
        )
    if spec.dry_run:
        return
    if "--umi" in shlex.split(hicstuff_options(spec)) and hicstuff_umi() is False:
        version = hicstuff_version()
        found = ".".join(str(part) for part in version) if version else "on the PATH"
        needed = ".".join(str(part) for part in HICSTUFF_UMI)
        raise RuntimeError(
            f"hicstuff {found} cannot remove the PCR duplicates of a Hi-C run by UMI: its "
            f"pipeline has no --umi, which hicstuff {needed} added. Upgrade hicstuff, or map "
            "without --umi."
        )
    if enzyme.lower() == MICROC_ENZYME and hicstuff_nucleosomes() is False:
        raise RuntimeError(
            _no_nucleosomes(
                "map a Micro-C library as tinymapper does, its map shifted to the dyads of "
                "its nucleosomes and their tracks and calls written"
            )
        )
    infers = not enzyme
    five_spm = hicstuff_mapping(spec.hicstuff_opts) == "5spm"
    if not infers and not five_spm:
        return
    version = hicstuff_version()
    if version is None:
        return
    found = ".".join(str(part) for part in version)
    if infers and version < HICSTUFF_INFERS_ENZYMES:
        raise RuntimeError(
            f"hicstuff {found} cannot infer the restriction enzymes from the reads, which "
            "tinymapper leaves to it without --restriction: it needs hicstuff 4.2.0 or newer. "
            "Upgrade hicstuff, or give the library's enzymes with --restriction"
        )
    if not five_spm or version >= HICSTUFF_5SPM:
        return
    raise RuntimeError(
        f"hicstuff {found} cannot map with --mapping 5spm, tinymapper's default since "
        "0.15.0: it needs hicstuff 4.1.0 or newer. Upgrade hicstuff, or map with bowtie2 "
        "as before: --hicstuff '--mapping iterative --duplicates --filter --plot --no-cleanup'"
    )


def require_nucleosomes(spec: JobSpec, what: str) -> None:
    """Refuse to run without hicstuff on the PATH, or with one without the
    command nucleosomes, older than 4.3.0, which cannot do what (a dry run is
    not checked)."""
    if spec.dry_run:
        return
    if not shutil.which("hicstuff"):
        raise RuntimeError(
            f"hicstuff not found in PATH, which is needed to {what}. "
            "Install it via: micromamba install -c bioconda hicstuff"
        )
    if hicstuff_nucleosomes() is False:
        raise RuntimeError(_no_nucleosomes(what))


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
    if cuts_at_no_site(spec.restriction) and spec.hicstuff_opts in (
        HICSTUFF_OPTS,
        HICSTUFF_OPTS_NO_SITES,
    ):
        logger.info(
            "hicstuff pipeline runs without --filter, which it refuses with --enzyme %s: %s",
            spec.restriction,
            hicstuff_options(spec),
        )
    if hicstuff_enzyme(spec) is None:
        logger.info(
            "No --restriction: hicstuff pipeline infers the restriction enzymes from the reads"
        )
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
    # No --enzyme: hicstuff infers the enzymes from the reads.
    enzyme = f"--enzyme {spec.restriction} " if spec.restriction else ""
    cmd = (
        f"hicstuff pipeline "
        f"--threads {spec.threads} "
        f"{enzyme}"
        f"--outdir {spec.output} "
        f"--prefix {prefix} "
        f"--tmpdir {paths.hicstuff_tmp_dir} "
        f"{hicstuff_options(spec)} "
        f"{hicstuff_balancing(spec.hicstuff_opts, spec.balance_opts)}"
        f"--force "
        f"--no-cleanup "
        f"--binning {spec.binning} "
        f"--exclude Mito,chrM,MT "
        f"--genome {paths.hic_genome_fasta} "
        f"{r1} {r2}"
    )
    try:
        run_cmd(cmd, log_file, spec.dry_run)
    except subprocess.CalledProcessError as error:
        found_none = hicstuff_enzyme(spec) is None and any(
            NO_ENZYME in log.read_text(encoding="utf-8", errors="replace")
            for log in _hicstuff_logs(spec)
        )
        if not found_none:
            raise
        raise RuntimeError(
            "hicstuff pipeline found no restriction enzyme in the reads, which it needs to "
            "filter the pairs (--filter): give the enzymes with --restriction "
            "(hicstuff enzyme -F <R1> -R <R2> tests the reads for them)"
        ) from error


def _distance_law(spec: JobSpec, paths: RunPaths, log_file: Path) -> None:
    """Generate distance-law (P(s)) plot + TSV."""
    logger.info("Generating distance law file")
    prefix = f"{spec.sample_base}^{spec.hash}"
    # The pairs hicstuff produced
    pairs = spec.output / f"{prefix}.{hicstuff_pairs(hicstuff_options(spec))}.pairs.gz"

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
        f"| samtools markdup -@ {spec.threads} -r {spec.markdup_umi_option}- - > {sorted_bam}",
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
    # The orientation maps beside it (hicstuff 4.3.0 or newer), at the same
    # resolutions
    for name in ORIENTATION_MAPS:
        for extension in (".mcool", ".cool"):
            _mv(
                spec.output / f"{prefix}.{name}{extension}",
                paths.sample_orientation_map(name, extension),
            )

    # forward + reverse BAMs
    tmp_prefix = paths.hicstuff_tmp_dir / prefix
    _mv(Path(f"{tmp_prefix}.for.bam"), paths.sample_aligned_genome_fwd)
    _mv(Path(f"{tmp_prefix}.rev.bam"), paths.sample_aligned_genome_rev)

    # pairs file (which variant hicstuff produced)
    kind = hicstuff_pairs(hicstuff_options(spec))
    destination = {
        "valid_idx_pcrfree": paths.sample_pairs_valid_idx_pcrfree,
        "valid_idx_filtered": paths.sample_pairs_valid_idx_filtered,
        "valid_idx": paths.sample_pairs_valid_idx,
    }[kind]
    _mv(spec.output / f"{prefix}.{kind}.pairs.gz", Path(f"{destination}.gz"))

    # The nucleosomes' tracks and calls, which hicstuff writes for a Micro-C
    # run (hicstuff 4.3.0 or newer): CPM tracks, named as tinymapper's are
    for name, attribute in NUCLEOSOME_FILES.items():
        _mv(spec.output / f"{prefix}.{name}", getattr(paths, attribute))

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
