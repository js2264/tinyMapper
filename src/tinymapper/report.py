"""The report of a run: its numbers, its MultiQC row and its page.

The report of one run of tinymapper, for one sample (CONVENTIONS.md § 12), in
the run's output directory, named after the sample:

- ``<sample>.report.txt``: every number of the report, for scripts, which
  :func:`read_report` reads back;
- ``<sample>.report_mqc.yaml``: the run's row of MultiQC's General Statistics
  table;
- ``<sample>.report.html``: a page to read the run with.

:func:`collect` gathers it from what the run left in its output directory, and
never runs a program: its log's header (the run's parameters), the statistics
it keeps in ``stats/<sample>/`` (samtools flagstat, stats and markdup, STAR's
log, tinymapper's counts), its peaks and its spike-in counts. A Hi-C run takes
its numbers from hicstuff's report, which tinymapper writes under the sample's
name in ``matrices/<sample>/``, and links to it. chromokit's report kit
(``tinymapper._report``) writes the files. A run writes its report at its end,
and ``tinymapper-report`` writes it again from the run's directory.

The report's format is :data:`FORMAT_VERSION`: a key, a column, a unit or a
MultiQC column that changes or goes raises it; one that comes does not.
``docs/formats.md`` documents every key.
"""

from __future__ import annotations

import logging
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

from tinymapper import __version__
from tinymapper._logging import read_header, to_seconds
from tinymapper._paths import RunPaths
from tinymapper._stats import kept, peaks_file
from tinymapper.models import JobSpec, TinyMapperMode

logger = logging.getLogger(__name__)

#: The version of the format of report.txt and report_mqc.yaml.
FORMAT_VERSION = 1

#: Where the report's keys are documented.
DOCS = "https://js2264.github.io/tinyMapper/formats/#the-report-of-a-run"

#: The page's template, which extends the kit's base.
TEMPLATE = Path(__file__).resolve().parent / "templates" / "report.html.j2"

#: tinymapper's columns in MultiQC's General Statistics table, which are also
#: the cards of the page's overview: (key, section, pconfig).
MQC_COLUMNS = (
    (
        "reads",
        "reads",
        {
            "title": "Reads",
            "description": "Reads sequenced: both reads of a pair",
            "format": "{:,.0f}",
            "min": 0,
        },
    ),
    (
        "mapped_pct",
        "reads",
        {
            "title": "Mapped",
            "description": "Share of the reads mapped to the genome",
            "suffix": "%",
            "min": 0,
            "max": 100,
            "format": "{:,.2f}",
        },
    ),
    (
        "kept_pct",
        "reads",
        {
            "title": "Kept",
            "description": "Share of the reads kept, filtered and without duplicates: "
            "those the tracks, the peaks and the contact maps are made from",
            "suffix": "%",
            "min": 0,
            "max": 100,
            "format": "{:,.2f}",
        },
    ),
    (
        "duplicates_pct",
        "reads",
        {
            "title": "Duplicates",
            "description": "Share of the mapped reads that are duplicates",
            "suffix": "%",
            "min": 0,
            "max": 100,
            "format": "{:,.2f}",
        },
    ),
    (
        "peaks",
        "peaks",
        {
            "title": "Peaks",
            "description": "Peaks called by MACS3 (ChIP-seq, ATAC-seq)",
            "format": "{:,.0f}",
            "min": 0,
        },
    ),
    (
        "frip_pct",
        "peaks",
        {
            "title": "FRiP",
            "description": "Share of the kept reads in peaks (ChIP-seq, ATAC-seq)",
            "suffix": "%",
            "min": 0,
            "max": 100,
            "format": "{:,.2f}",
        },
    ),
)

#: A run's log: logs/<sample>.tinymapper_<YYYYMMDDHHMMSS>.log.
_LOG_NAME = re.compile(r"^(?P<sample>.+)\.tinymapper_(?P<date>\d{14})\.log$")

#: The last line of a run that went to its end: what it wrote, and how long
#: it took.
_COMPLETED = re.compile(r"Pipeline completed successfully: .* after (\d+h \d+m \d+s)$")

#: The modes whose report has a fragments section: their fragments' sizes
#: tell how the library was made.
_FRAGMENT_MODES = (TinyMapperMode.mnase, TinyMapperMode.atac)

#: The plots' layout, which the page's palette colours.
_LAYOUT = {"margin": {"l": 60, "r": 20, "t": 30, "b": 50}, "hovermode": "closest"}


@dataclass(frozen=True)
class Run:
    """A run, as its log describes it.

    Attributes
    ----------
    outdir : Path
        The run's output directory.
    log : Path
        Its log, ``logs/<sample>.tinymapper_<date>.log``.
    header : dict
        The log's header: the version, the date, the command line and each
        parameter, as text.
    spec : JobSpec
        The run's parameters, its output directory being outdir.
    duration_s : int or None
        How long it took, from its log's last line.
    """

    outdir: Path
    log: Path
    header: dict[str, str]
    spec: JobSpec
    duration_s: int | None = None

    @property
    def sample(self) -> str:
        """The sample's name: the base name of its reads' prefix."""
        return self.spec.sample_base

    @property
    def paths(self) -> RunPaths:
        """The run's files."""
        spec = self.spec
        return RunPaths(
            outdir=self.outdir,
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


@dataclass
class Collected:
    """The report of a run, and what its page takes besides.

    Attributes
    ----------
    report : tinymapper._report.Report
        The report: its sections.
    figures : dict
        The page's plots, by the id of their place in it.
    inputs : dict
        What the page's header names: the reads, the genome, the input and
        the spike-in genome.
    links : dict
        The run's outputs that the page links to: links["files"], and for a
        Hi-C run links["hicstuff"], hicstuff's page.
    """

    report: object
    figures: dict = field(default_factory=dict)
    inputs: dict = field(default_factory=dict)
    links: dict = field(default_factory=dict)


def tool():
    """tinymapper, as its reports name it: its version, the report's format, its
    MultiQC columns and its page's template."""
    from tinymapper._report import Tool

    return Tool(
        name="tinymapper",
        version=__version__,
        format_version=FORMAT_VERSION,
        columns=MQC_COLUMNS,
        description="tinymapper runs: the reads, the shares mapped, kept and duplicated, "
        "the peaks and the share of the reads in them",
        docs=DOCS,
        template=TEMPLATE,
    )


def read_report(path):
    """Read a report.txt back: its sections, by name, each its keys and their
    values as text, and its tables, as pandas.DataFrame of text; None where a
    value is NA. Needs pandas."""
    from tinymapper._report import read_txt

    return read_txt(path)


def report_paths(outdir: Path, sample: str) -> list[Path]:
    """The files of the report of sample in outdir: its report.txt, its page
    and its report_mqc.yaml, in that order."""
    from tinymapper._report import report_files

    return [Path(outdir) / name for name in report_files(sample)]


# ---------------------------------------------------------------------------
# The runs
# ---------------------------------------------------------------------------


def spec_from_header(header: dict[str, str], outdir: Path) -> JobSpec:
    """The run's parameters, from its log's header, its output directory being
    outdir (the header's may be relative to where the run started)."""
    for key in ("mode", "sample", "genome", "hash"):
        if not header.get(key):
            raise ValueError(f"The log's header has no {key}: is it a tinymapper log?")

    def flag(key: str) -> bool:
        return header.get(key, "").lower() == "true"

    fields: dict[str, object] = {
        "mode": header["mode"],
        "sample": header["sample"],
        "genome": header["genome"],
        "output": outdir,
        "hash": header["hash"],
        "keep_duplicates": flag("duplicates"),
        "umi": flag("umi"),
        "as_single_end": flag("as-single-end"),
        "keep_intermediate": flag("keepIntermediate"),
    }
    texts = {
        "input": "input",
        "calibration": "calibration",
        "alignment": "alignment",
        "filter": "filter_opts",
        "blacklist": "blacklist",
        "gsize": "gsize",
        "hicstuff": "hicstuff_opts",
        "restriction": "restriction",
        "binning": "binning",
        "balance": "balance_opts",
        "MNaseSizes": "mnase_sizes",
    }
    for key, name in texts.items():
        if key in header:
            fields[name] = header[key]
    if header.get("threads"):
        fields["threads"] = int(header["threads"])
    if header.get("extend-reads"):
        fields["extend_reads_len"] = int(header["extend-reads"])
    return JobSpec.model_validate(fields)


def _last_line(path: Path) -> str:
    """The last line of a file that is not empty."""
    last = ""
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.strip():
                last = line.rstrip("\n")
    return last


def read_run(outdir: Path, log: Path) -> Run:
    """The run of log, whose outputs are in outdir.

    Raises
    ------
    ValueError
        If log is not a tinymapper log, or the log of a dry run.
    """
    header = read_header(log)
    if header.get("dry-run", "").lower() == "true":
        raise ValueError(f"{log} is the log of a dry run, which has no report.")
    outdir = Path(outdir).absolute()
    spec = spec_from_header(header, outdir)
    match = _COMPLETED.search(_last_line(log))
    duration = to_seconds(match[1]) if match else None
    return Run(
        outdir=outdir, log=Path(log).absolute(), header=header, spec=spec, duration_s=duration
    )


def find_runs(outdir: Path, *, sample: str | None = None, log: Path | None = None) -> list[Run]:
    """The runs whose report is written: the run of log; or else the newest
    run of each sample (of sample alone, if given) that went to its end, by
    the date in its log's name.

    Parameters
    ----------
    outdir : Path
        The runs' output directory, whose ``logs/`` holds their logs.
    sample : str
        A sample's name, or the path prefix given to ``tinymapper --sample``.
    log : Path
        A run's log.

    Raises
    ------
    FileNotFoundError
        If outdir holds no log of a run that went to its end (of sample).
    ValueError
        If log is not the newest run of its sample in outdir that went to
        its end: ``stats/<sample>/`` holds that run's statistics.
    """
    outdir = Path(outdir).absolute()
    logs = outdir / "logs"
    if log is not None:
        run = read_run(outdir, Path(log))
        _refuse_older(run, _newest_runs(logs, run.sample).get(run.sample))
        return [run]
    wanted = Path(sample).name if sample else None
    newest = _newest_runs(logs, wanted)
    if not newest:
        of = f" of {wanted}" if wanted else ""
        raise FileNotFoundError(
            f"No log{of} of a run that went to its end in {logs}: "
            "<sample>.tinymapper_<date>.log, which tinymapper 0.15.0 and newer write."
        )
    return [read_run(outdir, path) for _, (_, path) in sorted(newest.items())]


def _newest_runs(logs: Path, wanted: str | None) -> dict[str, tuple[str, Path]]:
    """The newest run of each sample (of wanted alone, if given) in the folder
    logs that went to its end, and was not a dry run: by sample, the date in
    its log's name and its log."""
    newest: dict[str, tuple[str, Path]] = {}
    for path in sorted(logs.glob("*.tinymapper_*.log")) if logs.is_dir() else []:
        match = _LOG_NAME.match(path.name)
        if match is None or not path.is_file():
            continue
        name = match["sample"]
        if wanted is not None and name != wanted:
            continue
        if not _COMPLETED.search(_last_line(path)):
            continue
        if read_header(path).get("dry-run", "").lower() == "true":
            continue
        if name not in newest or match["date"] > newest[name][0]:
            newest[name] = (match["date"], path)
    return newest


def _refuse_older(run: Run, newest: tuple[str, Path] | None) -> None:
    """Refuse the report of a run older than the newest run of its sample that
    went to its end: the statistics in ``stats/<sample>/`` are the newest's,
    and would make its report. A run reports itself before its last line, so
    that it is not yet the newest that went to its end."""
    match = _LOG_NAME.match(run.log.name)
    if newest is None or match is None or newest[0] <= match["date"]:
        return
    raise ValueError(
        f"{run.log.name} is not the newest run of {run.sample}: stats/{run.sample}/ "
        f"holds the statistics of {newest[1].name}, which its report would take."
    )


# ---------------------------------------------------------------------------
# The programs' statistics
# ---------------------------------------------------------------------------


def _number(text: str) -> int | float | None:
    """A number written by a program: an int, a float, or None."""
    text = text.strip().rstrip("%")
    try:
        return int(text)
    except ValueError:
        pass
    try:
        return float(text)
    except ValueError:
        return None


def read_flagstat(path: Path) -> dict[str, int]:
    """``samtools flagstat``'s counts, by their description ("primary",
    "primary mapped", "paired in sequencing"…): the reads that passed QC and
    those that failed it, together. Empty if path does not exist."""
    counts: dict[str, int] = {}
    if not path.is_file():
        return counts
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        match = re.match(r"(\d+) \+ (\d+) ([^(]+)", line)
        if match:
            counts.setdefault(match[3].strip(), int(match[1]) + int(match[2]))
    return counts


def read_samtools_stats(path: Path) -> tuple[dict[str, int | float], list[tuple[int, int]]]:
    """``samtools stats``' summary numbers (its SN lines), by their name
    without the colon ("reads mapped"…), and its insert sizes (IS lines):
    (size, pairs). Empty if path does not exist."""
    summary: dict[str, int | float] = {}
    sizes: list[tuple[int, int]] = []
    if not path.is_file():
        return summary, sizes
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        fields = line.split("\t")
        if fields[0] == "SN" and len(fields) >= 3:
            value = _number(fields[2])
            if value is not None:
                summary[fields[1].rstrip(":")] = value
        elif fields[0] == "IS" and len(fields) >= 3:
            sizes.append((int(fields[1]), int(fields[2])))
    return summary, sizes


def read_markdup(path: Path) -> dict[str, int]:
    """``samtools markdup -f``'s counts, by their name ("EXAMINED",
    "DUPLICATE PRIMARY TOTAL"…). Empty if path does not exist."""
    counts: dict[str, int] = {}
    if not path.is_file():
        return counts
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        key, _, value = line.partition(":")
        number = _number(value)
        if isinstance(number, int):
            counts[key.strip()] = number
    return counts


def read_star_log(path: Path) -> dict[str, int | float]:
    """STAR's ``Log.final.out``, its numbers by their label ("Number of input
    reads"…). Empty if path does not exist."""
    numbers: dict[str, int | float] = {}
    if not path.is_file():
        return numbers
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        label, sep, value = line.partition("|")
        number = _number(value) if sep else None
        if number is not None:
            numbers[label.strip()] = number
    return numbers


def read_counts(path: Path) -> dict[str, int]:
    """tinymapper's counts (``<sample>.counts.txt``): a name and a number per
    line. Empty if path does not exist."""
    counts: dict[str, int] = {}
    if not path.is_file():
        return counts
    for line in path.read_text(encoding="utf-8").splitlines():
        key, _, value = line.partition("\t")
        if value.strip().isdigit():
            counts[key.strip()] = int(value)
    return counts


def read_sections(path: Path) -> dict[str, dict[str, str | None]]:
    """The sections of a report.txt (chromokit's format: hicstuff's report),
    each its keys and their values as text, None for NA; its tables are left
    out. Empty if path does not exist. Needs no pandas, as read_txt does."""
    sections: dict[str, dict[str, str | None]] = {}
    current = None
    if not path.is_file():
        return sections
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        match = re.fullmatch(r"\[(table: )?([a-z][a-z0-9_]*)\]", line.strip())
        if match:
            current = None if match[1] else sections.setdefault(match[2], {})
            continue
        if current is not None:
            key, _, value = line.partition(" ")
            value = value.strip()
            current[key] = None if value == "NA" else value
    return sections


# ---------------------------------------------------------------------------
# The numbers
# ---------------------------------------------------------------------------


def _pct(part: float | None, whole: float | None) -> float | None:
    """part as a percentage of whole; None where either is missing or whole is
    zero."""
    if part is None or not whole:
        return None
    return 100 * part / whole


def _relative(path: Path | None, start: Path) -> str | None:
    """path relative to start, as the page links to it; None if it is not there."""
    if path is None or not path.exists():
        return None
    return os.path.relpath(path, start)


def run_section(run: Run) -> dict[str, object]:
    """The run's parameters, as its log's header gives them, and how long it
    took."""
    header = run.header
    spec = run.spec
    started = header.get("date")
    return {
        "version": header.get("version"),
        "started": started.replace(" ", "T") if started else None,
        "duration_s": run.duration_s,
        "hash": spec.hash,
        "mode": spec.mode.value,
        "sample": spec.sample,
        "genome": spec.genome,
        "input": spec.input or None,
        "calibration": spec.calibration or None,
        "threads": spec.threads,
        "duplicates_kept": spec.keep_duplicates,
        "umi": spec.umi,
        "alignment": spec.alignment or None,
        "filter": spec.filter_opts or None,
        "blacklist": spec.blacklist or None,
        "gsize": spec.gsize if spec.do_peaks else None,
        "extend_reads": spec.extend_reads_len,
        "mnase_sizes": spec.mnase_sizes if spec.mode == TinyMapperMode.mnase else None,
        "hicstuff": spec.hicstuff_opts if spec.is_hic else None,
        # None when left to hicstuff, which infers the enzymes (the section
        # hicstuff's enzyme says which)
        "restriction": (spec.restriction or None) if spec.is_hic else None,
        "binning": spec.binning if spec.is_hic else None,
        "as_single_end": spec.as_single_end if spec.mode == TinyMapperMode.shotgun else None,
    }


def reads_section(run: Run, *, of_input: bool = False) -> dict[str, object]:
    """The reads of the sample (or of the input) and where they went: mapped,
    kept and duplicated, from the statistics in ``stats/<name>/``."""
    spec, paths = run.spec, run.paths
    name = spec.input_base if of_input else spec.sample_base
    flagstat = read_flagstat(paths.stats_file(name, "flagstat"))
    summary, _ = read_samtools_stats(paths.stats_file(name, "stats"))
    markdup = read_markdup(paths.stats_file(name, "markdup"))
    paired = flagstat.get("paired in sequencing", 0) > 0 if flagstat else None
    reads = flagstat.get("primary")
    mapped = flagstat.get("primary mapped")
    if spec.mode == TinyMapperMode.rna:
        # STAR's BAM holds the mapped reads only: its log counts the reads, a
        # pair as one.
        star = read_star_log(paths.stats_file(name, "star"))
        sequenced = star.get("Number of input reads")
        reads = None if sequenced is None else int(sequenced) * (2 if paired else 1)
    in_bam = summary.get("reads mapped")
    flagged = summary.get("reads duplicated", 0) if not spec.keep_duplicates else 0
    kept_reads = None if in_bam is None else int(in_bam - flagged)
    duplicates = markdup.get("DUPLICATE PRIMARY TOTAL", markdup.get("DUPLICATE TOTAL"))
    examined = markdup.get("EXAMINED")
    return {
        "paired": paired,
        "reads": reads,
        "mapped": mapped,
        "mapped_pct": _pct(mapped, reads),
        "kept": kept_reads,
        "kept_pct": _pct(kept_reads, reads),
        "duplicates": duplicates,
        "duplicates_pct": _pct(duplicates, examined),
    }


def hicstuff_report_paths(run: Run) -> list[Path]:
    """hicstuff's report of a Hi-C run, which tinymapper writes under the
    sample's name in ``matrices/<sample>/``."""
    return report_paths(run.paths.hicstuff_report_dir, run.sample)


def hic_sections(run: Run) -> tuple[dict[str, object], dict[str, object]]:
    """A Hi-C run's reads (as reads_section counts them: a pair is two reads)
    and its hicstuff section, from hicstuff's report: its read pairs, the
    share mapped, the duplicates, the pairs kept and the trans ratio."""
    txt, html, _ = hicstuff_report_paths(run)
    sections = read_sections(txt)
    pairs = sections.get("pairs", {})
    contacts = sections.get("contacts", {})

    def number(values: dict, key: str) -> int | float | None:
        value = values.get(key)
        return None if value is None else _number(value)

    reads = number(pairs, "reads")
    final_pairs = number(pairs, "final_pairs")
    duplicate_pairs = number(pairs, "duplicates")
    kept_reads = None if final_pairs is None else 2 * final_pairs
    reads_section = {
        "paired": True,
        "reads": reads,
        "mapped": number(pairs, "mapped_reads"),
        "mapped_pct": number(pairs, "mapped_reads_pct"),
        "kept": kept_reads,
        "kept_pct": _pct(kept_reads, reads),
        "duplicates": None if duplicate_pairs is None else 2 * duplicate_pairs,
        "duplicates_pct": number(pairs, "duplicates_pct"),
    }
    hicstuff = {
        "version": sections.get("report", {}).get("hicstuff_version"),
        # What the run cut the genome with: --restriction, or the enzymes
        # hicstuff inferred from the reads (or its chunk size, without any)
        "enzyme": sections.get("run", {}).get("enzyme"),
        "read_pairs": number(pairs, "read_pairs"),
        "mapped_pairs": number(pairs, "mapped_pairs"),
        "final_pairs": final_pairs,
        "trans_ratio": number(contacts, "trans_ratio"),
        "report": _relative(html, run.outdir),
    }
    return reads_section, hicstuff


def calibration_section(run: Run) -> dict[str, object]:
    """The spike-in calibration of a ChIP-seq run: the reads of the sample and
    of the input on each genome, filtered, the occupancy ratio and the
    scaling factor of the scaled track, from the run's counts file."""
    values: list[str] = []
    statfile = run.paths.statfile
    if statfile.is_file():
        values = [line.split("\t")[1] for line in statfile.read_text().splitlines() if "\t" in line]
    numbers = [_number(value) for value in values] if len(values) == 6 else [None] * 6
    sample_genome, input_genome, sample_spikein, input_spikein, ori, scaling = numbers
    return {
        "spikein": run.spec.spikein_base,
        "sample_genome_reads": sample_genome,
        "sample_spikein_reads": sample_spikein,
        "sample_spikein_pct": _pct(sample_spikein, _sum(sample_genome, sample_spikein)),
        "input_genome_reads": input_genome,
        "input_spikein_reads": input_spikein,
        "input_spikein_pct": _pct(input_spikein, _sum(input_genome, input_spikein)),
        "ori": ori,
        "scaling_factor": scaling,
    }


def _sum(*values: float | None) -> float | None:
    """The sum of *values*, or None if one of them is unknown."""
    known = [value for value in values if value is not None]
    return sum(known) if len(known) == len(values) else None


def peaks_section(run: Run) -> dict[str, object]:
    """The peaks MACS3 called, and the share of the kept reads in them (FRiP)."""
    peaks = peaks_file(run.spec)
    count = None
    if peaks.is_file():
        with open(peaks, encoding="utf-8", errors="replace") as handle:
            count = sum(1 for line in handle if line.strip() and not line.startswith("#"))
    counts = read_counts(run.paths.stats_file(run.sample, "counts"))
    counted, in_peaks = counts.get("reads_counted"), counts.get("reads_in_peaks")
    return {
        "peaks": count,
        "reads_counted": counted,
        "reads_in_peaks": in_peaks,
        "frip_pct": _pct(in_peaks, counted),
        "file": _relative(peaks, run.outdir),
    }


def _median(sizes: list[tuple[int, int]]) -> int | None:
    """The median size of a histogram: (size, count)."""
    total = sum(count for _, count in sizes)
    if not total:
        return None
    seen = 0
    for size, count in sorted(sizes):
        seen += count
        if 2 * seen >= total:
            return size
    return None  # pragma: no cover - the loop returns


def fragments_section(run: Run) -> tuple[dict[str, object], list[tuple[int, int]]]:
    """The sizes of the kept fragments (paired-end runs), from ``samtools
    stats``: their median, mean and spread, and for MNase-seq the share in
    the run's size window (--MNaseSizes). Also the sizes, for the plot."""
    summary, sizes = read_samtools_stats(run.paths.stats_file(run.sample, "stats"))
    pairs = sum(count for _, count in sizes) if sizes else None
    section: dict[str, object] = {
        "pairs": pairs,
        "median_bp": _median(sizes),
        "mean_bp": summary.get("insert size average") if sizes else None,
        "sd_bp": summary.get("insert size standard deviation") if sizes else None,
    }
    if run.spec.mode == TinyMapperMode.mnase:
        low, high = int(run.spec.mnase_min_size), int(run.spec.mnase_max_size)
        inside = sum(count for size, count in sizes if low <= size <= high)
        section.update(
            window_min_bp=low,
            window_max_bp=high,
            in_window_pct=_pct(inside, pairs) if sizes else None,
        )
    return section, sizes


def strands_section(run: Run) -> dict[str, object]:
    """The kept reads of an RNA-seq run on each strand, as the stranded tracks
    split them (deepTools' --filterRNAstrand, for dUTP libraries)."""
    counts = read_counts(run.paths.stats_file(run.sample, "counts"))
    forward, reverse = counts.get("forward"), counts.get("reverse")
    return {
        "forward": forward,
        "reverse": reverse,
        "forward_pct": _pct(forward, _sum(forward, reverse)),
    }


def files_section(run: Run) -> dict[str, str | None]:
    """The run's main outputs, relative to its output directory: its log, its
    BAM, its peaks, its contact maps and hicstuff's report, each None if the
    run has none."""
    spec, paths = run.spec, run.paths
    hic = spec.is_hic
    return {
        "log": _relative(run.log, run.outdir),
        "bam": None if hic else _relative(kept(spec, paths), run.outdir),
        "peaks": _relative(peaks_file(spec), run.outdir) if spec.do_peaks else None,
        "mcool": _relative(paths.sample_mcool, run.outdir) if hic else None,
        "hicstuff_report": _relative(hicstuff_report_paths(run)[1], run.outdir) if hic else None,
    }


def collect(
    run: Run, *, duration_s: int | None = None, report_dir: Path | None = None
) -> Collected:
    """Gather the report of a run, from what it left in its directory.

    Parameters
    ----------
    run : Run
        The run (see find_runs).
    duration_s : int
        How long the run took, in seconds, for the run's own report, written
        before its log's last line; by default, from that line.
    report_dir : Path
        Where the page will be, which its links start from; by default, the
        run's directory.

    Returns
    -------
    Collected
        The report (see the module's docstring), the page's plots, the inputs
        its header names and the outputs it links to.
    """
    from tinymapper._report import Report, report_files, report_section

    spec = run.spec
    report_dir = Path(report_dir or run.outdir)
    section_run = run_section(run)
    if duration_s is not None:
        section_run["duration_s"] = duration_s
    sections: dict[str, dict] = {
        "report": report_section(tool(), run.sample, {"outdir": str(run.outdir)}),
        "run": section_run,
        "commands": {"tinymapper": run.header.get("cmd")},
    }
    sizes: list[tuple[int, int]] = []
    if spec.is_hic:
        sections["reads"], sections["hicstuff"] = hic_sections(run)
    else:
        sections["reads"] = reads_section(run)
        if spec.mode == TinyMapperMode.chip and spec.do_input:
            sections["input"] = reads_section(run, of_input=True)
        if spec.do_calibration:
            sections["calibration"] = calibration_section(run)
        if spec.do_peaks:
            sections["peaks"] = peaks_section(run)
        if spec.mode in _FRAGMENT_MODES:
            sections["fragments"], sizes = fragments_section(run)
        if spec.mode == TinyMapperMode.rna:
            sections["strands"] = strands_section(run)
    sections["files"] = files_section(run)
    report = Report(sections=sections)

    txt, _, mqc = report_files(run.sample)
    outputs = [run.log, *sorted(_outputs(run))]
    links: dict[str, object] = {
        "files": [os.path.relpath(path, report_dir) for path in outputs]
        + [name for name in (txt, mqc) if (report_dir / name).exists()]
    }
    hicstuff_page = hicstuff_report_paths(run)[1]
    if spec.is_hic and hicstuff_page.is_file():
        links["hicstuff"] = os.path.relpath(hicstuff_page, report_dir)
    inputs = {"Reads": spec.sample, "Genome": spec.genome}
    if spec.input:
        inputs["Input"] = spec.input
    if spec.calibration:
        inputs["Spike-in"] = spec.calibration
    return Collected(report=report, figures=figures(report, sizes), inputs=inputs, links=links)


def _outputs(run: Run) -> list[Path]:
    """The run's outputs: the files that carry its hash, but its temporary
    ones, and its statistics, but those of another run of the sample."""
    found = []
    tmp = run.outdir / "tmp"
    for path in run.outdir.rglob(f"*{run.spec.hash}*"):
        if path.is_file() and tmp not in path.parents and path.suffix not in (".log", ".err"):
            found.append(path)
    names = [run.sample] + ([run.spec.input_base] if run.spec.input_base else [])
    for name in names:
        stats = run.outdir / "stats" / name
        if stats.is_dir():
            found.extend(path for path in stats.iterdir() if path.is_file())
    if run.spec.is_hic:
        found.extend(path for path in hicstuff_report_paths(run) if path.is_file())
    return found


# ---------------------------------------------------------------------------
# The page's plots
# ---------------------------------------------------------------------------


def figures(report, sizes: list[tuple[int, int]]) -> dict[str, dict]:
    """The plots of the page, as Plotly figures (data and layout), by the id of
    their place: where the reads went (plot-reads), and the fragments' sizes
    (plot-fragments), each left out when the run gives nothing to draw. A
    colour left out follows the page's palette."""
    plots: dict[str, dict] = {}
    rows = [("Sample", report.sections["reads"])]
    if "input" in report.sections:
        rows.append(("Input", report.sections["input"]))
    labels = ["Mapped", "Kept", "Duplicates"]
    data = []
    for name, reads in rows:
        shares = [reads.get("mapped_pct"), reads.get("kept_pct"), reads.get("duplicates_pct")]
        if all(share is None for share in shares):
            continue
        data.append(
            {
                "type": "bar",
                "orientation": "h",
                "name": name,
                "x": [share or 0 for share in shares],
                "y": labels,
                "text": ["NA" if share is None else f"{share:.1f}%" for share in shares],
                "textposition": "outside",
                "cliponaxis": False,
                "hovertemplate": f"{name}: %{{y}}, %{{x:.2f}}%<extra></extra>",
            }
        )
    if data:
        plots["plot-reads"] = {
            "data": data,
            "layout": {
                **_LAYOUT,
                "height": 260 if len(data) == 1 else 320,
                "barmode": "group",
                "showlegend": len(data) > 1,
                "margin": {"l": 100, "r": 40, "t": 30, "b": 50},
                "xaxis": {"title": {"text": "Share (%)"}, "range": [0, 105]},
                "yaxis": {"autorange": "reversed"},
            },
        }
    shown = [(size, count) for size, count in sorted(sizes) if size <= 1000]
    if shown:
        fragments = report.sections["fragments"]
        layout = {
            **_LAYOUT,
            "height": 320,
            "xaxis": {"title": {"text": "Fragment size (bp)"}, "range": [0, shown[-1][0]]},
            "yaxis": {"title": {"text": "Pairs"}, "rangemode": "tozero"},
        }
        if "window_min_bp" in fragments:
            layout["shapes"] = [
                {
                    "type": "rect",
                    "xref": "x",
                    "yref": "paper",
                    "x0": fragments["window_min_bp"],
                    "x1": fragments["window_max_bp"],
                    "y0": 0,
                    "y1": 1,
                    "opacity": 0.12,
                    "line": {"width": 0},
                    "fillcolor": "#7f7f7f",
                }
            ]
        plots["plot-fragments"] = {
            "data": [
                {
                    "type": "scatter",
                    "mode": "lines",
                    "fill": "tozeroy",
                    "x": [size for size, _ in shown],
                    "y": [count for _, count in shown],
                    "hovertemplate": "%{y:,} pairs of %{x} bp<extra></extra>",
                }
            ],
            "layout": layout,
        }
    return plots


# ---------------------------------------------------------------------------
# Writing it
# ---------------------------------------------------------------------------


def write_report(
    outdir: Path,
    *,
    log: Path | None = None,
    sample: str | None = None,
    report_dir: Path | None = None,
    force: bool = False,
    duration_s: int | None = None,
) -> list[str]:
    """Write the report of a run, from its output directory.

    Parameters
    ----------
    outdir : Path
        The run's output directory. It is only read.
    log : Path
        The run's log; by default, the newest log of sample's runs that went
        to their end, in ``outdir/logs``.
    sample : str
        The sample, when log is not given; by default, the only sample of
        outdir.
    report_dir : Path
        The report's directory, made if missing; by default, outdir.
    force : bool
        Replace the report of the same sample in report_dir; without it, an
        existing one is refused before anything is read.
    duration_s : int
        How long the run took, in seconds (see collect).

    Returns
    -------
    list of str
        The report's files: its report.txt, its page and its report_mqc.yaml.

    Raises
    ------
    FileNotFoundError
        If outdir holds no log of a run (of sample) that went to its end.
    FileExistsError
        If a file of the report exists and force is not set.
    ValueError
        If outdir holds the runs of several samples and none is named, or log
        is not a tinymapper log.
    """
    runs = find_runs(outdir, sample=sample, log=log)
    if len(runs) > 1:
        names = ", ".join(run.sample for run in runs)
        raise ValueError(f"{outdir} holds the runs of several samples ({names}): name one.")
    return _write(runs[0], report_dir=report_dir, force=force, duration_s=duration_s)


def write_reports(
    outdir: Path,
    *,
    sample: str | None = None,
    log: Path | None = None,
    report_dir: Path | None = None,
    force: bool = False,
) -> list[str]:
    """Write the report of each run that find_runs finds in outdir: the run of
    log, or the newest of each sample (of sample alone, if given). Without
    force, an existing report refuses them all, before any is written.

    Returns
    -------
    list of str
        The files of the reports, three per run.
    """
    runs = find_runs(outdir, sample=sample, log=log)
    if not force:
        for run in runs:
            _refuse_existing(report_paths(Path(report_dir or run.outdir), run.sample))
    written: list[str] = []
    for run in runs:
        written += _write(run, report_dir=report_dir, force=True)
    return written


def _refuse_existing(paths: list[Path]) -> None:
    existing = [str(path) for path in paths if os.path.lexists(path)]
    if existing:
        raise FileExistsError(
            f"The report exists already: {', '.join(existing)}. Use --force to overwrite it."
        )


def _write(
    run: Run,
    *,
    report_dir: Path | None = None,
    force: bool = False,
    duration_s: int | None = None,
) -> list[str]:
    from tinymapper._report import write_report as write_files

    report_dir = Path(report_dir or run.outdir)
    if not force:
        _refuse_existing(report_paths(report_dir, run.sample))
    report_dir.mkdir(parents=True, exist_ok=True)
    collected = collect(run, duration_s=duration_s, report_dir=report_dir)
    written = write_files(
        collected.report,
        str(report_dir),
        tool(),
        figures=collected.figures,
        links=collected.links,
        inputs=collected.inputs,
        mode=run.spec.mode.value,
    )
    for path in written:
        if path.endswith("_mqc.yaml"):
            _declare_every_column(Path(path))
    logger.info("The report of %s: %s", run.sample, ", ".join(written))
    return written


def _declare_every_column(path: Path) -> None:
    """Declare every General Statistics column in the MultiQC file at path.

    The kit's writer declares only the columns the sample has a value in, and
    MultiQC keeps the columns of the last file of an id it reads: a Hi-C run's
    file, which has no peaks, would hide the peaks and the FRiP of every
    ChIP-seq run beside it. MultiQC hides a column no sample fills.
    """
    import yaml

    comment, _, body = path.read_text(encoding="utf-8").partition("\n")
    content = yaml.safe_load(body)
    content["pconfig"] = [{key: dict(config)} for key, _section, config in MQC_COLUMNS]
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(f"{comment}\n")
        yaml.safe_dump(
            content, handle, sort_keys=False, default_flow_style=False, allow_unicode=True
        )


__all__ = [
    "DOCS",
    "FORMAT_VERSION",
    "MQC_COLUMNS",
    "Collected",
    "Run",
    "collect",
    "find_runs",
    "read_report",
    "report_paths",
    "spec_from_header",
    "tool",
    "write_report",
    "write_reports",
]
