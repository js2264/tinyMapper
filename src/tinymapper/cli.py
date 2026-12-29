"""rich-click CLI — exact long-form flag parity with tinyMapper.sh.

Entry points (registered in pyproject.toml):

- ``tinymapper``: a run, which writes its log in ``logs/`` and its report at
  its end;
- ``tinymapper-report``: the report of runs, written again from their output
  directory; it logs to stderr only (CONVENTIONS.md § 11).

``data/tinyMapper.sh`` is a thin ``exec tinymapper "$@"`` wrapper so the
legacy call surface continues to work unchanged.
"""

from __future__ import annotations

import logging
import shlex
import sys
from pathlib import Path

import rich_click as click

from tinymapper import __version__
from tinymapper._logging import DATE_FORMAT, LOG_FORMAT
from tinymapper.models import HICSTUFF_OPTS, RESTRICTION, JobSpec, TinyMapperMode
from tinymapper.runner import TinyMapperRunner

# Use a concise help style matching tinyMapper.sh output
click.rich_click.USE_MARKDOWN = False
click.rich_click.SHOW_ARGUMENTS = True
click.rich_click.OPTION_GROUPS = {
    "tinymapper": [
        {
            "name": "Required",
            "options": ["--mode", "--sample", "--genome"],
        },
        {
            "name": "Core optional",
            "options": ["--output", "--threads"],
        },
        {
            "name": "Alignment / filtering",
            "options": [
                "--alignment",
                "--filter",
                "--blacklist",
                "--gsize",
                "--duplicates",
                "--umi",
                "--extend-reads",
            ],
        },
        {
            "name": "HiC and MicroC",
            "options": [
                "--hicstuff",
                "--restriction",
                "--binning",
                "--balance",
            ],
        },
        {
            "name": "ChIP",
            "options": [
                "--input",
                "--calibration",
            ],
        },
        {
            "name": "MNase",
            "options": ["--MNaseSizes"],
        },
        {
            "name": "Shotgun",
            "options": ["--as-single-end"],
        },
        {
            "name": "Output",
            "options": [
                "--keepIntermediate",
                "--dry-run",
                "--help",
                "--version",
            ],
        },
    ]
}


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(__version__, "-v", "--version", prog_name="tinyMapper")
# ---- Required ----
@click.option(
    "-m",
    "--mode",
    required=True,
    type=click.Choice(
        [m.value for m in TinyMapperMode],
        case_sensitive=False,
    ),
    help="Mapping mode (ChIP, MNase, ATAC, RNA, HiC, MicroC, shotgun).",
)
@click.option(
    "-s",
    "--sample",
    required=True,
    help=(
        "Path prefix to sample FASTQ files.  "
        "For ~/reads/JS001_R{1,2}.fq.gz use --sample ~/reads/JS001"
    ),
)
@click.option(
    "-g",
    "--genome",
    required=True,
    help=(
        "Path prefix to reference genome.  "
        "For ~/genome/W303/W303.fa use --genome ~/genome/W303/W303"
    ),
)
# ---- Core optional ----
@click.option(
    "-o",
    "--output",
    default="results",
    show_default=True,
    type=click.Path(path_type=Path),
    help="Directory to store results.",
)
@click.option(
    "-i",
    "--input",
    default="",
    help="(ChIP) Path prefix to input/control sample.",
)
@click.option(
    "-c",
    "--calibration",
    default="",
    help="(ChIP) Path prefix to spikein/calibration genome.",
)
@click.option(
    "-t",
    "--threads",
    default=8,
    show_default=True,
    type=int,
    help="Number of CPU threads.",
)
# ---- Alignment / filtering ----
@click.option(
    "-a",
    "--alignment",
    default="",
    show_default=False,
    help="Extra options passed to bwa-mem2 mem (use single quotes).",
)
@click.option(
    "-f",
    "--filter",
    "filter_opts",
    default="-f 0x001 -f 0x002 -F 0x004 -F 0x008 -q 10",
    show_default=True,
    help="Filtering options for samtools view (use single quotes).",
)
@click.option(
    "-bl",
    "--blacklist",
    default="",
    help="BED file of blacklist regions for bamCoverage.",
)
@click.option(
    "-gs",
    "--gsize",
    default="13000000",
    show_default=True,
    help="Effective genome size for macs3 peak calling.",
)
@click.option(
    "-d",
    "--duplicates",
    is_flag=True,
    default=False,
    help="Keep duplicate reads (default: remove duplicates).",
)
@click.option(
    "--umi",
    is_flag=True,
    default=False,
    help=(
        "Tell duplicates by UMI, then remove or flag them as without it: reads at the same "
        "coordinates are duplicates only if their names end with the same UMI, @<read>_<UMI> "
        "(umi_tools extract, autobcl2fastq) or @<read>:<UMI>, the 8th field of an Illumina "
        "name (BCL Convert); macs3 then keeps every read left.  The first read of each FASTQ "
        "file must carry one.  Needs samtools 1.16 or newer; Hi-C and Micro-C pass --umi to hicstuff (4.4.0 or "
        "newer).  "
        "Not with --duplicates."
    ),
)
@click.option(
    "-e",
    "--extend-reads",
    "extend_reads_len",
    default=None,
    type=int,
    help=(
        "Fragment length for single-end --extendReads in bamCoverage/bamCompare.  "
        "Required when single-end FASTQs are detected (optional for RNA); "
        "ignored for paired-end."
    ),
)
# ---- HiC ----
@click.option(
    "-hic",
    "--hicstuff",
    "hicstuff_opts",
    default=HICSTUFF_OPTS,
    show_default=True,
    help=(
        "Extra arguments passed to hicstuff pipeline.  The default maps with "
        "bwa mem -5SPM (hicstuff 4.1.0 or newer); '--mapping iterative' maps "
        "with bowtie2, as tinymapper did before 0.15.0.  With MicroC, or a "
        "restriction that cuts at no site (mnase, dnase, a chunk size), the "
        "default leaves out --filter, which hicstuff refuses with them."
    ),
)
@click.option(
    "-re",
    "--restriction",
    default=RESTRICTION,
    show_default="none: hicstuff infers them from the reads; mnase with MicroC",
    help=(
        "Restriction enzyme(s) for HiC (e.g. DpnII,HinfI), as hicstuff pipeline --enzyme "
        "takes them.  Left out, hicstuff (4.2.0 or newer) infers them from the reads.  "
        "MicroC takes mnase alone."
    ),
)
@click.option(
    "-b",
    "--binning",
    default="500",
    show_default=True,
    help="Minimum bin resolution for HiC matrix (bp); comma-separated for multi-res.",
)
@click.option(
    "-ba",
    "--balance",
    "balance_opts",
    default="",
    help=(
        "Arguments of cooler balance, which balances each resolution of the .mcool, given "
        "to hicstuff pipeline as --balancing-args; those of --hicstuff win "
        "(default: none, cooler balance's defaults)."
    ),
)
# ---- MNase ----
@click.option(
    "-M",
    "--MNaseSizes",
    "mnase_sizes",
    default="130,200",
    show_default=True,
    help="Min,Max fragment size for MNase track.",
)
# ---- Shotgun ----
@click.option(
    "--as-single-end",
    "as_single_end",
    is_flag=True,
    default=False,
    help=(
        "(shotgun) Map R1 and R2 independently as single-end reads (legacy behaviour).  "
        "Ignored for all other modes."
    ),
)
# ---- Output behaviour ----
@click.option(
    "-k",
    "--keepIntermediate",
    "keep_intermediate",
    is_flag=True,
    default=False,
    help="Keep intermediate SAM / unmapped FASTQ files.",
)
@click.option(
    "--dry-run",
    "dry_run",
    is_flag=True,
    default=False,
    help="Log commands without executing them.",
)
def cli(
    mode: str,
    sample: str,
    genome: str,
    output: Path,
    input: str,
    calibration: str,
    threads: int,
    alignment: str,
    filter_opts: str,
    blacklist: str,
    gsize: str,
    duplicates: bool,
    umi: bool,
    extend_reads_len: int | None,
    hicstuff_opts: str,
    restriction: str,
    binning: str,
    balance_opts: str,
    mnase_sizes: str,
    as_single_end: bool,
    keep_intermediate: bool,
    dry_run: bool,
) -> None:
    """tinyMapper — map and process sequencing reads.

    \b
    Modes:
      ChIP    — ChIP-seq (bwa-mem2 → samtools → bamCoverage → macs3)
      RNA     — RNA-seq  (STAR → samtools → bamCoverage × 3)
      ATAC    — ATAC-seq (bwa-mem2 → samtools → bamCoverage → macs3)
      MNase   — MNase-seq (bwa-mem2 → samtools → size filter → 3 tracks → nucleosomes)
      HiC     — Hi-C     (hicstuff pipeline → cooler → mcool)
      MicroC  — Micro-C  (hicstuff pipeline -e mnase → mcool, nucleosome tracks)
      shotgun — Shotgun  (bwa-mem2 paired-end → samtools → bamCoverage)

    \b
    Examples:
      tinymapper -m ChIP -s ~/HB44 -g ~/genomes/R64-1-1/R64-1-1 -o ~/results
      tinymapper -m RNA  -s ~/AB4  -g ~/genomes/W303/W303 -o ~/results
      tinymapper -m HiC  -s ~/CH266 -g ~/genomes/W303/W303 --binning 1000
      tinymapper -m MicroC -s ~/MP275 -g ~/genomes/W303/W303 --binning 100
    """
    logging.basicConfig(level=logging.INFO, format=LOG_FORMAT, datefmt=DATE_FORMAT)

    try:
        spec = JobSpec(
            mode=mode,
            sample=sample,
            genome=genome,
            output=output,
            input=input,
            calibration=calibration,
            threads=threads,
            alignment=alignment,
            filter_opts=filter_opts,
            blacklist=blacklist,
            gsize=gsize,
            keep_duplicates=duplicates,
            umi=umi,
            extend_reads_len=extend_reads_len,
            as_single_end=as_single_end,
            hicstuff_opts=hicstuff_opts,
            restriction=restriction,
            binning=binning,
            balance_opts=balance_opts,
            mnase_sizes=mnase_sizes,
            keep_intermediate=keep_intermediate,
            dry_run=dry_run,
        )
    except Exception as exc:
        click.echo(f"Error: {exc}", err=True)
        sys.exit(1)

    command = shlex.join(["tinymapper", *sys.argv[1:]])
    runner = TinyMapperRunner(spec, command=command)
    exit_code = runner.run()
    sys.exit(exit_code)


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(__version__, "-v", "--version", prog_name="tinymapper-report")
@click.argument(
    "run_dir",
    metavar="RUN_DIR",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
)
@click.option(
    "-s",
    "--sample",
    default=None,
    metavar="NAME",
    help=(
        "The sample whose newest run is reported: its name, or the path prefix "
        "given to tinymapper --sample (default: every sample of RUN_DIR)."
    ),
)
@click.option(
    "-l",
    "--log",
    default=None,
    metavar="FILE",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help=(
        "The run's log, logs/<sample>.tinymapper_<date>.log: the newest of its sample, whose "
        "statistics stats/<sample>/ holds (default: the newest of each sample)."
    ),
)
@click.option(
    "-o",
    "--outdir",
    default=None,
    metavar="DIR",
    type=click.Path(file_okay=False, path_type=Path),
    help="Directory of the reports, made if missing (default: RUN_DIR).",
)
@click.option("-F", "--force", is_flag=True, help="Overwrite an existing report.")
def report(
    run_dir: Path, sample: str | None, log: Path | None, outdir: Path | None, force: bool
) -> None:
    """Write the report of tinymapper runs: their numbers, their MultiQC rows and their pages.

    It reads what a run left in RUN_DIR, its output directory, and never runs
    it again: its log, the statistics in stats/<sample>/, its peaks, and, for
    a Hi-C run, hicstuff's report. It writes <sample>.report.txt,
    <sample>.report_mqc.yaml, which MultiQC gathers into one table over
    samples, and <sample>.report.html. tinymapper writes it at the end of each
    run.
    """
    logging.basicConfig(level=logging.INFO, format=LOG_FORMAT, datefmt=DATE_FORMAT)
    from tinymapper.report import write_reports

    try:
        write_reports(run_dir, sample=sample, log=log, report_dir=outdir, force=force)
    except (FileNotFoundError, FileExistsError, ValueError) as err:
        raise click.ClickException(str(err)) from err
