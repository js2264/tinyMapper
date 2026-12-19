"""End-to-end integration tests for all tinyMapper modes.

Each test invokes ``tinymapper`` and verifies the command exits cleanly.
The suite runs if *either* of the following conditions is met:

1. The ``autotinymapper_tm`` micromamba environment is available and contains
   a working ``tinymapper`` installation.
2. All CLI dependencies listed in ``env/tinymapper.yaml`` are present on
   ``PATH`` (i.e. the current environment already has them installed).

The entire suite is skipped when neither condition is satisfied.

Run from the repo root so that relative paths like ``tests/testChIP`` resolve
correctly against the bundled test FASTQ files. The test genomes' indexes are
built first, if they are not there (``tests/build_indexes.sh``).

Each run is checked as CONVENTIONS.md §§ 11 and 12 say: its log,
``logs/<sample>.tinymapper_<date>.log``, has hicstuff's header and a last line
that says how long it took; its report, ``<sample>.report.txt``, reads back,
with the numbers of its mode; and MultiQC merges the samples' rows.
"""

from __future__ import annotations

import collections
import csv
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

from tinymapper._logging import read_header
from tinymapper.report import read_sections

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).parent.parent
TESTS_DIR = REPO_ROOT / "tests"
TESTS_RESULTS_DIR = REPO_ROOT / "tests_results"
ENV_NAME = "autotinymapper_tm"


# ---------------------------------------------------------------------------
# Purge results directory before running tests
# ---------------------------------------------------------------------------
@pytest.fixture(scope="session", autouse=True)
def purge_results():
    """Delete the tests_results directory before running any tests."""
    if TESTS_RESULTS_DIR.exists():
        shutil.rmtree(TESTS_RESULTS_DIR)


# ---------------------------------------------------------------------------
# Skip marker
# ---------------------------------------------------------------------------

# Conda package name → executable(s) to check on PATH.
# At least one executable per entry must be found.
_CONDA_TO_BINS: dict[str, list[str]] = {
    "bwa-mem2": ["bwa-mem2"],
    "bowtie2": ["bowtie2"],
    "star": ["STAR", "star"],
    "samtools": ["samtools"],
    "deeptools": ["bamCoverage"],
    "macs3": ["macs3"],
    "hicstuff": ["hicstuff"],
    "cooler": ["cooler"],
    "bedtools": ["bedtools"],
    "ucsc-bedgraphtobigwig": ["bedGraphToBigWig"],
    "mawk": ["mawk"],
    "tree": ["tree"],
    "java-jdk": ["java"],
}


def _env_available() -> bool:
    """Return True if the autotinymapper_tm micromamba env exists and has tinymapper."""
    micromamba = shutil.which("micromamba")
    if not micromamba:
        return False
    result = subprocess.run(
        [micromamba, "run", "-n", ENV_NAME, "tinymapper", "--version"],
        capture_output=True,
        timeout=30,
    )
    return result.returncode == 0


def _deps_available() -> bool:
    """Return True if all CLI tools from env/tinymapper.yaml are on PATH."""
    import re

    yaml_path = REPO_ROOT / "env" / "tinymapper.yaml"
    if not yaml_path.exists():
        return False
    # Parse dependency names (strip version specifiers and leading dashes)
    with yaml_path.open() as fh:
        lines = fh.readlines()
    in_deps = False
    declared: list[str] = []
    for line in lines:
        stripped = line.strip()
        if stripped == "dependencies:":
            in_deps = True
            continue
        # The pip sub-section's packages too: hicstuff is one, until bioconda
        # has its 4.3.0
        if in_deps and stripped.startswith("- ") and not stripped.startswith("- pip"):
            pkg = re.split(r"[>=<!\s]", stripped[2:])[0].lower()
            declared.append(pkg)
    # Check executables
    for pkg in declared:
        bins = _CONDA_TO_BINS.get(pkg)
        if bins is None:
            continue  # no executable to check (e.g. pip)
        if not any(shutil.which(b) for b in bins):
            return False
    # Also require tinymapper itself
    return shutil.which("tinymapper") is not None


_USE_ENV = _env_available()
_USE_DIRECT = not _USE_ENV and _deps_available()

requires_env = pytest.mark.skipif(
    not (_USE_ENV or _USE_DIRECT),
    reason=(
        f"micromamba env '{ENV_NAME}' not available and "
        "not all dependencies from env/tinymapper.yaml are installed"
    ),
)

skip_on_ci = pytest.mark.skipif(
    os.getenv("GITHUB_ACTIONS") == "true", reason="Skipped on GitHub Actions"
)

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _in_env(cmd: list[str]) -> list[str]:
    """cmd, run in the micromamba environment when the tests use it."""
    return ["micromamba", "run", "-n", ENV_NAME, *cmd] if _USE_ENV else cmd


@pytest.fixture(scope="session", autouse=True)
def genome_indexes():
    """Build the test genomes' indexes, which git does not keep, if they are
    not there."""
    if _USE_ENV or _USE_DIRECT:
        subprocess.run(
            _in_env(["bash", str(TESTS_DIR / "build_indexes.sh"), "4"]),
            check=True,
            cwd=str(REPO_ROOT),
            timeout=1200,
        )


def _run(args: list[str], output_dir: Path) -> subprocess.CompletedProcess[str]:
    """Run tinymapper with *args*, via the micromamba env or directly."""
    output_dir.mkdir(parents=True, exist_ok=True)
    if _USE_ENV:
        cmd = [
            "micromamba",
            "run",
            "-n",
            ENV_NAME,
            "tinymapper",
            *args,
            "--output",
            str(output_dir),
        ]
    else:
        cmd = ["tinymapper", *args, "--output", str(output_dir)]
    print(f"Running command: {' '.join(cmd)}")
    return subprocess.run(
        cmd,
        capture_output=False,
        cwd=str(REPO_ROOT),
        timeout=600,
    )


def _sample(name: str) -> str:
    return str(TESTS_DIR / name)


def _newest_log(output_dir: Path, sample: str) -> Path:
    logs = sorted((output_dir / "logs").glob(f"{sample}.tinymapper_*.log"))
    assert logs, f"no logs/{sample}.tinymapper_<date>.log in {output_dir}"
    return logs[-1]


def _check_run(output_dir: Path, sample: str, mode: str) -> dict:
    """The run's log and report, as CONVENTIONS.md §§ 11 and 12 say; its
    report's sections, as text."""
    log = _newest_log(output_dir, sample)
    assert re.fullmatch(rf"{re.escape(sample)}\.tinymapper_\d{{14}}\.log", log.name)
    lines = log.read_text().splitlines()
    assert re.fullmatch(r"## tinymapper: v\S+ log file", lines[0])
    header = read_header(log)
    assert header["mode"] == mode
    assert re.fullmatch(r"[A-Z0-9]{6}", header["hash"])
    assert header["cmd"].startswith("tinymapper ")
    assert re.search(
        r" :: INFO :: Pipeline completed successfully: .+ after \d+h \d+m \d+s$", lines[-1]
    )
    assert log.with_suffix(".err").is_file()

    sections = read_sections(output_dir / f"{sample}.report.txt")
    assert sections["report"]["sample"] == sample
    assert sections["run"]["hash"] == header["hash"]
    assert sections["run"]["mode"] == mode
    reads = sections["reads"]
    assert int(reads["reads"]) > 0
    assert 0 < float(reads["mapped_pct"]) <= 100
    assert 0 < float(reads["kept_pct"]) <= 100
    mqc = yaml.safe_load((output_dir / f"{sample}.report_mqc.yaml").read_text())
    assert mqc["id"] == "tinymapper"
    assert list(mqc["data"]) == [sample]
    assert (output_dir / f"{sample}.report.html").is_file()
    return sections


def _genome(name: str) -> str:
    return str(TESTS_DIR / name)


def _records(bam: Path) -> list[list[str]]:
    """The records of a BAM file, as samtools view writes them, split."""
    result = subprocess.run(
        _in_env(["samtools", "view", str(bam)]), capture_output=True, text=True, check=True
    )
    return [line.split("\t") for line in result.stdout.splitlines()]


def _blacklist(name: str) -> str:
    return str(TESTS_DIR / name)


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------


@requires_env
def test_chip_sample_only():
    result = _run(
        ["-m", "ChIP", "-s", _sample("testChIP"), "-g", _genome("R64-1-1/R64-1-1"), "-k"],
        TESTS_RESULTS_DIR / "chip_sample_only",
    )
    assert result.returncode == 0, "ChIP (sample only) failed"
    sections = _check_run(TESTS_RESULTS_DIR / "chip_sample_only", "testChIP", "ChIP")
    assert "input" not in sections
    assert sections["peaks"]["peaks"] is not None


@requires_env
def test_chip_with_input():
    result = _run(
        [
            "-m",
            "ChIP",
            "--sample",
            _sample("testChIP"),
            "--input",
            _sample("testChIP.input"),
            "--genome",
            _genome("R64-1-1/R64-1-1"),
            "--blacklist",
            _blacklist("blacklist.bed"),
            "-k",
        ],
        TESTS_RESULTS_DIR / "chip_with_input",
    )
    assert result.returncode == 0, "ChIP (sample + input) failed"
    output = TESTS_RESULTS_DIR / "chip_with_input"
    sections = _check_run(output, "testChIP", "ChIP")
    assert int(sections["input"]["reads"]) > 0
    peaks = sections["peaks"]
    assert peaks["peaks"] is not None
    assert int(peaks["reads_in_peaks"]) <= int(peaks["reads_counted"])
    # MultiQC names its MACS2 row after the sample, read on this line
    xls = output / peaks["file"].replace("_peaks.narrowPeak", "_peaks.xls")
    assert "# name = testChIP\n" in xls.read_text()
    # samtools' statistics, under the sample's and the input's names
    for name in ("testChIP", "testChIP.input"):
        for kind in ("flagstat", "stats", "markdup"):
            assert (output / "stats" / name / f"{name}.{kind}.txt").is_file()


@requires_env
def test_chip_with_input_and_calibration():
    result = _run(
        [
            "-m",
            "ChIP",
            "--sample",
            _sample("testChIP"),
            "--input",
            _sample("testChIP.input"),
            "--genome",
            _genome("R64-1-1/R64-1-1"),
            "--calibration",
            _genome("CBS138/CBS138"),
        ],
        TESTS_RESULTS_DIR / "chip_with_input_and_calibration",
    )
    assert result.returncode == 0, "ChIP (sample + input + calibration) failed"
    output = TESTS_RESULTS_DIR / "chip_with_input_and_calibration"
    sections = _check_run(output, "testChIP", "ChIP")
    calibration = sections["calibration"]
    assert calibration["spikein"] == "CBS138"
    assert float(calibration["scaling_factor"]) > 0
    # Without --keepIntermediate, the alignments go: the spike-in's too
    assert not list(output.rglob("*.sam"))


@skip_on_ci
@requires_env
def test_rna():
    result = _run(
        ["-m", "RNA", "-s", _sample("testRNA"), "-g", _genome("R64-1-1/R64-1-1"), "-k"],
        TESTS_RESULTS_DIR / "rna",
    )
    assert result.returncode == 0, "RNA failed"
    output = TESTS_RESULTS_DIR / "rna"
    strands = _check_run(output, "testRNA", "RNA")["strands"]
    assert int(strands["forward"]) + int(strands["reverse"]) > 0
    assert (output / "stats" / "testRNA" / "testRNA.Log.final.out").is_file()


@requires_env
def test_mnase():
    result = _run(
        [
            "-m",
            "MNase",
            "-s",
            _sample("testMNase"),
            "-g",
            _genome("R64-1-1/R64-1-1"),
            "--MNaseSizes",
            "70,250",
            "-k",
        ],
        TESTS_RESULTS_DIR / "mnase",
    )
    assert result.returncode == 0, "MNase failed"
    output = TESTS_RESULTS_DIR / "mnase"
    fragments = _check_run(output, "testMNase", "MNase")["fragments"]
    assert int(fragments["pairs"]) > 0
    assert (fragments["window_min_bp"], fragments["window_max_bp"]) == ("70", "250")
    assert 0 < float(fragments["in_window_pct"]) <= 100
    # The window, both included, and the central 40 bp of each fragment, its
    # two mates at the same position, checked by hand on a pair
    bams = output / "bam" / "genome" / "testMNase"
    (window,) = bams.glob("*^filtered^70-250^*.bam")
    (central,) = bams.glob("*^filtered^40bp^*.bam")
    kept = _records(window)
    assert all(70 <= abs(int(record[8])) <= 250 for record in kept)
    forward = next(record for record in kept if int(record[8]) > 0)
    start, size = int(forward[3]), int(forward[8])
    records = _records(central)
    assert all(len(record) == 11 for record in records)
    pair = [record for record in records if record[0] == forward[0]]
    assert len(pair) == 2
    for record in pair:
        assert int(record[3]) == int(record[7]) == start + (size - 40) // 2
        assert (record[5], abs(int(record[8])), record[9]) == ("40M", 40, "*")
    # The nucleosomes, which hicstuff nucleosomes calls
    tracks = output / "tracks" / "testMNase"
    (calls,) = tracks.glob("*^filtered^70-250^*.nucleosomes.bed")
    lines = calls.read_text().splitlines()
    assert lines[0].startswith("#chrom\tstart\tend\tname\tscore")
    assert lines[1] == "#fragment_sizes_bp=70,250"
    assert len(lines) > 2
    assert len(list(tracks.glob("*^filtered^70-250^*.nucleosome_positions.CPM.bw"))) == 1
    assert not list(tracks.glob("*.nucleosome_positions.bw"))


@requires_env
def test_atac_paired():
    result = _run(
        [
            "-m",
            "ATAC",
            "-s",
            _sample("testATAC"),
            "-g",
            _genome("R64-1-1/R64-1-1"),
            "--blacklist",
            _blacklist("blacklist.bed"),
            "-k",
        ],
        TESTS_RESULTS_DIR / "atac_paired",
    )
    assert result.returncode == 0, "ATAC (paired-end) failed"
    sections = _check_run(TESTS_RESULTS_DIR / "atac_paired", "testATAC", "ATAC")
    assert int(sections["fragments"]["median_bp"]) > 0
    assert sections["peaks"]["peaks"] is not None


@requires_env
def test_atac_single_end():
    result = _run(
        ["-m", "ATAC", "-s", _sample("testATAC_se"), "-g", _genome("R64-1-1/R64-1-1"), "-k"],
        TESTS_RESULTS_DIR / "atac_single_end",
    )
    assert result.returncode == 1, "ATAC (single-end w/o extend) failed"


@requires_env
def test_atac_single_end_with_extend():
    result = _run(
        [
            "-m",
            "ATAC",
            "-s",
            _sample("testATAC_se"),
            "-g",
            _genome("R64-1-1/R64-1-1"),
            "--extend-reads",
            "500",
            "-k",
        ],
        TESTS_RESULTS_DIR / "atac_single_end",
    )
    assert result.returncode == 0, "ATAC (single-end w/ extend) failed"
    sections = _check_run(TESTS_RESULTS_DIR / "atac_single_end", "testATAC_se", "ATAC")
    assert sections["reads"]["paired"] == "false"
    assert sections["fragments"]["pairs"] is None


@requires_env
def test_hic():
    result = _run(
        [
            "-m",
            "HiC",
            "-s",
            _sample("testHiC"),
            "-g",
            _genome("R64-1-1/R64-1-1"),
            "--binning",
            "2000",
            "--restriction",
            "DpnII,HinfI",
            "-k",
        ],
        TESTS_RESULTS_DIR / "hic",
    )
    assert result.returncode == 0, "HiC failed"
    output = TESTS_RESULTS_DIR / "hic"
    sections = _check_run(output, "testHiC", "HiC")
    assert float(sections["hicstuff"]["trans_ratio"]) > 0
    # hicstuff's report, under the sample's name, beside the contact maps
    hicstuff = output / "matrices" / "testHiC"
    assert sections["hicstuff"]["report"] == "matrices/testHiC/testHiC.report.html"
    mqc = yaml.safe_load((hicstuff / "testHiC.report_mqc.yaml").read_text())
    assert (mqc["id"], list(mqc["data"])) == ("hicstuff", ["testHiC"])
    # The pipeline's own report, under <sample>^<hash>, is gone. With -k,
    # hicstuff's temporary directory keeps its files, but not the bwa index it
    # built there, as large as the genome's (without -k: test_hic_bowtie2)
    assert not list(output.glob("testHiC^*.report*"))
    (tmp,) = (output / "tmp").glob("testHiC^*")
    assert list(tmp.glob("*.pairs"))
    assert not [path for path in tmp.iterdir() if path.is_dir()]


@requires_env
def test_hic_infers_its_enzymes():
    """Without --restriction, hicstuff pipeline runs without --enzyme, and
    infers the enzymes from the reads: the report names them. The log names
    the programs of the run, with their paths and versions."""
    output = TESTS_RESULTS_DIR / "hic_inferred"
    result = _run(
        [
            "-m",
            "HiC",
            "-s",
            _sample("testHiC"),
            "-g",
            _genome("R64-1-1/R64-1-1"),
            "--binning",
            "2000",
        ],
        output,
    )
    assert result.returncode == 0, "HiC without --restriction failed"
    sections = _check_run(output, "testHiC", "HiC")
    assert sections["run"]["restriction"] is None
    assert "DpnII" in (sections["hicstuff"]["enzyme"] or "").split(",")
    (hicstuff_log,) = output.glob("testHiC^*.hicstuff_*.log")
    assert "--enzyme" not in hicstuff_log.read_text().splitlines()[2]
    log = _newest_log(output, "testHiC").read_text()
    for program in ("hicstuff", "samtools", "bedtools"):
        assert re.search(rf" :: INFO :: {program}: \S+ \(version \d+\.\d+[^)]*\)\n", log)


@requires_env
def test_microc():
    """A Micro-C run: hicstuff pipeline with --enzyme mnase, without
    --filter, its map shifted by hicstuff's default, 73 bp, and the tracks and
    calls of its nucleosomes in tracks/<sample>/."""
    output = TESTS_RESULTS_DIR / "microc"
    result = _run(
        [
            "-m",
            "MicroC",
            "-s",
            _sample("testHiC"),
            "-g",
            _genome("R64-1-1/R64-1-1"),
            "--binning",
            "2000",
        ],
        output,
    )
    assert result.returncode == 0, "MicroC failed"
    sections = _check_run(output, "testHiC", "MicroC")
    assert sections["run"]["restriction"] == "mnase"
    (hicstuff_log,) = output.glob("testHiC^*.hicstuff_*.log")
    log = hicstuff_log.read_text()
    assert "## enzyme: mnase" in log and "--filter" not in log.splitlines()[2]
    assert "Nucleosome shift: 73 bp (default for -e mnase -m 5spm)." in log
    tracks = output / "tracks" / "testHiC"
    (calls,) = tracks.glob("testHiC^mapped_R64-1-1^*.nucleosomes.bed")
    assert calls.read_text().splitlines()[1] == "#nucleosome_shift_bp=73"
    assert len(list(tracks.glob("*.nucleosome_positions.CPM.bw"))) == 1
    assert len(list(tracks.glob("*.nucleosome_coverage.CPM.bw"))) == 1
    assert list((output / "pairs" / "testHiC").glob("*.valid_idx_pcrfree.pairs.gz"))
    # The contact map, and its three orientation maps, at its resolutions
    matrices = output / "matrices" / "testHiC"
    for name in ("", ".same_strand", ".inward", ".outward"):
        assert len(list(matrices.glob(f"testHiC^mapped_R64-1-1^*{name}.mcool"))) == (
            4 if name == "" else 1
        )
    assert not list(output.glob("testHiC^*.nucleosome*"))
    assert not list(output.glob("testHiC^*.mcool"))


# ---------------------------------------------------------------------------
# --umi
# ---------------------------------------------------------------------------


def _umi_reads(
    source: Path, dest: Path, n_pairs: int, single: bool = False
) -> dict[str, list[tuple[str, str]]]:
    """Write <dest>_R1.fq.gz and <dest>_R2.fq.gz (R1 alone, single): the first
    n_pairs read pairs (reads) of source's FASTQ files (<source>.fastq.gz,
    single), each read pair's name ending with a random UMI,
    as autobcl2fastq writes them (@<read>_<UMI> <comment>), and after a tenth
    of them a copy with their UMI, a PCR duplicate (<read>.pcr_<UMI>), and
    after another tenth a copy with another UMI, another molecule at the same
    place (<read>.other_<UMI>). Returns the names of the copies, each with its
    read pair's, by kind."""
    import gzip
    import random

    rng = random.Random(2026)

    def draw() -> str:
        return "".join(rng.choices("ACGT", k=9))

    mates = (1,) if single else (1, 2)
    records = {}
    for mate in mates:
        pattern = f"{source.name}.f*q.gz" if single else f"{source.name}_R{mate}.f*q.gz"
        (path,) = source.parent.glob(pattern)
        with gzip.open(path, "rt") as handle:
            lines = [line for _, line in zip(range(4 * n_pairs), handle, strict=False)]
        records[mate] = [lines[k : k + 4] for k in range(0, len(lines), 4)]
    copies: dict[str, list[tuple[str, str]]] = {"pcr": [], "other": []}
    outputs = {mate: [] for mate in mates}
    for k in range(len(records[1])):
        read = records[1][k][0][1:].split(maxsplit=1)[0]
        umi = draw()
        named = {f"{read}_{umi}": umi}
        if k % 10 == 0:
            named[f"{read}.pcr_{umi}"] = umi
            copies["pcr"].append((f"{read}.pcr_{umi}", f"{read}_{umi}"))
        elif k % 10 == 5:
            other = draw()
            while other == umi:
                other = draw()
            named[f"{read}.other_{other}"] = other
            copies["other"].append((f"{read}.other_{other}", f"{read}_{umi}"))
        for mate in mates:
            _, sequence, plus, quality = records[mate][k]
            mate_comment = records[mate][k][0].split(maxsplit=1)[1]
            for name in named:
                outputs[mate].append(f"@{name} {mate_comment}{sequence}{plus}{quality}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    for mate, lines in outputs.items():
        with gzip.open(f"{dest}_R{mate}.fq.gz", "wt") as handle:
            handle.writelines(lines)
    return copies


def _bam_names(output_dir: Path, sample: str) -> set[str]:
    """The read names of a run's filtered BAM."""
    (bam,) = (output_dir / "bam" / "genome" / sample).glob(f"{sample}^mapped_*^filtered^*.bam")
    return {record[0] for record in _records(bam)}


def _markdup_duplicates(output_dir: Path, sample: str) -> int:
    text = (output_dir / "stats" / sample / f"{sample}.markdup.txt").read_text()
    return int(re.search(r"^DUPLICATE TOTAL: (\d+)$", text, re.MULTILINE)[1])


@requires_env
def test_umi_tells_duplicates_by_umi():
    """Reads whose names end with a UMI, mapped with --umi and without:
    samtools markdup removes a PCR duplicate, which carries the UMI of its read
    pair, or its read pair, either way; with --umi, it keeps a read pair at
    the same place with another UMI, which it removes without."""
    reads = TESTS_RESULTS_DIR / "umi_reads" / "testUMI"
    copies = _umi_reads(TESTS_DIR / "testShotgun", reads, 20000)
    names = {}
    for name, extra in (("umi", ["--umi"]), ("coordinates", [])):
        output = TESTS_RESULTS_DIR / f"shotgun_{name}"
        result = _run(
            ["-m", "shotgun", "-s", str(reads), "-g", _genome("R64-1-1/R64-1-1"), *extra],
            output,
        )
        assert result.returncode == 0, f"shotgun ({name}) failed"
        sections = _check_run(output, "testUMI", "shotgun")
        assert sections["run"]["umi"] == ("true" if extra else "false")
        names[name] = _bam_names(output, "testUMI")
    # The copies and their read pairs that a run kept: one, or both. A read
    # pair and its copy are duplicates where their mates align alike, which
    # bwa-mem2 does but for the mates it places at random among equal hits:
    # proportions, of the read pairs the runs kept
    kept = {}
    for kind in ("pcr", "other"):
        present = [
            set(pair) for pair in copies[kind] if set(pair) & (names["umi"] | names["coordinates"])
        ]
        assert len(present) > len(copies[kind]) / 4
        for run, run_names in names.items():
            counts = collections.Counter(len(run_names & pair) for pair in present)
            kept[run, kind] = {k: counts[k] / len(present) for k in (0, 1, 2)}
    # By UMI, one of a read pair and its PCR duplicate, and both of a read
    # pair and another molecule at its place; by coordinates, one at most
    assert kept["umi", "pcr"][1] > 0.95
    assert kept["umi", "other"][2] > 0.95
    assert kept["coordinates", "pcr"][2] < 0.05
    assert kept["coordinates", "other"][2] < 0.05
    assert len(names["umi"]) > len(names["coordinates"])
    duplicates = {
        name: _markdup_duplicates(TESTS_RESULTS_DIR / f"shotgun_{name}", "testUMI")
        for name in names
    }
    assert 0 < duplicates["umi"] < duplicates["coordinates"]


@requires_env
def test_umi_needs_reads_that_carry_one():
    """--umi with reads that carry no UMI stops the run before it maps
    anything, naming the FASTQ file."""
    output = TESTS_RESULTS_DIR / "shotgun_umi_without"
    result = _run(
        ["-m", "shotgun", "-s", _sample("testShotgun"), "-g", _genome("R64-1-1/R64-1-1"), "--umi"],
        output,
    )
    assert result.returncode == 1
    log = _newest_log(output, "testShotgun").read_text()
    assert "testShotgun_R1.fastq.gz carry none: its first read is named NS500150:" in log
    assert "[EXEC]" not in log
    assert not list((output / "bam").rglob("*.bam"))


@requires_env
@pytest.mark.parametrize(
    ("mode", "source", "single", "extra"),
    [("ATAC", "testATAC_se", True, ["--extend-reads", "500"]), ("ChIP", "testChIP", False, [])],
    ids=["single-end", "paired-end"],
)
def test_umi_peaks(mode, source, single, extra):
    """With --umi, macs3 keeps every read that markdup left (--keep-dup all):
    of single-end reads, from copies without their flagged duplicates, which
    go once it is done."""
    reads = TESTS_RESULTS_DIR / "umi_reads" / f"{source}UMI"
    _umi_reads(TESTS_DIR / source, reads, 100000, single=single)
    output = TESTS_RESULTS_DIR / f"{source}_umi"
    result = _run(
        ["-m", mode, "-s", str(reads), "-g", _genome("R64-1-1/R64-1-1"), "--umi", *extra],
        output,
    )
    assert result.returncode == 0, f"{mode} (--umi) failed"
    sections = _check_run(output, reads.name, mode)
    assert sections["run"]["umi"] == "true"
    assert int(sections["peaks"]["peaks"]) > 0
    log = _newest_log(output, reads.name).read_text()
    assert re.search(r"\[EXEC\] macs3 callpeak .*--keep-dup all ", log)
    assert bool(re.search(r"\[EXEC\] samtools view .*-F 0x400 -o \S+\.nodup\.bam ", log)) is single
    assert not list(output.rglob("*.nodup.bam"))


def _hicstuff_has_umi() -> bool:
    result = subprocess.run(
        _in_env(["hicstuff", "pipeline", "--help"]), capture_output=True, text=True
    )
    return result.returncode == 0 and "--umi" in result.stdout


@requires_env
def test_hic_umi():
    """A Hi-C run with --umi gives it to hicstuff, which removes the
    duplicate pairs by UMI (a hicstuff newer than 4.3.0)."""
    if not _hicstuff_has_umi():
        pytest.skip("hicstuff pipeline has no --umi: it needs a hicstuff newer than 4.3.0")
    reads = TESTS_RESULTS_DIR / "umi_reads" / "testHiCUMI"
    copies = _umi_reads(TESTS_DIR / "testHiC", reads, 50000)
    output = TESTS_RESULTS_DIR / "hic_umi"
    result = _run(
        [
            "-m",
            "HiC",
            "-s",
            str(reads),
            "-g",
            _genome("R64-1-1/R64-1-1"),
            "--binning",
            "2000",
            "--restriction",
            "DpnII,HinfI",
            "--umi",
        ],
        output,
    )
    assert result.returncode == 0, "HiC (--umi) failed"
    sections = _check_run(output, "testHiCUMI", "HiC")
    assert sections["run"]["umi"] == "true"
    log = _newest_log(output, "testHiCUMI").read_text()
    assert re.search(r"\[EXEC\] hicstuff pipeline .*--umi", log)
    assert re.search(r"\[EXEC\] .*samtools markdup .*--barcode-rgx", log)
    (pairs,) = (output / "pairs" / "testHiCUMI").glob("*.valid_idx_pcrfree.pairs.gz")
    import gzip

    with gzip.open(pairs, "rt") as handle:
        names = {line.split("\t", 1)[0] for line in handle if not line.startswith("#")}
    assert names and all(re.search(r"_[ACGT]{9}$", name) for name in names)
    # Of a read pair and its PCR duplicate, one stays; of a read pair and
    # another molecule at its coordinates, both
    for kind, kept in (("pcr", 1), ("other", 2)):
        present = [set(pair) for pair in copies[kind] if set(pair) & names]
        assert len(present) > len(copies[kind]) / 4
        share = sum(len(pair & names) == kept for pair in present) / len(present)
        assert share > 0.95, (kind, share)


@requires_env
def test_shotgun():
    result = _run(
        ["-m", "shotgun", "-s", _sample("testShotgun"), "-g", _genome("R64-1-1/R64-1-1"), "-k"],
        TESTS_RESULTS_DIR / "shotgun",
    )
    assert result.returncode == 0, "shotgun failed"
    _check_run(TESTS_RESULTS_DIR / "shotgun", "testShotgun", "shotgun")


@requires_env
def test_shotgun_as_se_noextend():
    result = _run(
        [
            "-m",
            "shotgun",
            "-s",
            _sample("testShotgun"),
            "-g",
            _genome("R64-1-1/R64-1-1"),
            "--as-single-end",
            "-k",
        ],
        TESTS_RESULTS_DIR / "shotgun",
    )
    assert result.returncode == 1, "shotgun (as se, no extend) failed"


@requires_env
def test_shotgun_as_se():
    result = _run(
        [
            "-m",
            "shotgun",
            "-s",
            _sample("testShotgun"),
            "-g",
            _genome("R64-1-1/R64-1-1"),
            "--as-single-end",
            "--extend-reads",
            "2000",
            "-k",
        ],
        TESTS_RESULTS_DIR / "shotgun",
    )
    assert result.returncode == 0, "shotgun (as se) failed"
    sections = _check_run(TESTS_RESULTS_DIR / "shotgun", "testShotgun", "shotgun")
    assert sections["run"]["as_single_end"] == "true"


@requires_env
def test_shotgun_se():
    result = _run(
        [
            "-m",
            "shotgun",
            "-s",
            _sample("testShotgun_se"),
            "-g",
            _genome("R64-1-1/R64-1-1"),
            "--blacklist",
            _blacklist("blacklist.bed"),
            "--extend-reads",
            "200",
            "-k",
        ],
        TESTS_RESULTS_DIR / "shotgun",
    )
    assert result.returncode == 0, "shotgun failed"
    sections = _check_run(TESTS_RESULTS_DIR / "shotgun", "testShotgun_se", "shotgun")
    assert sections["reads"]["paired"] == "false"


@requires_env
def test_hic_bowtie2():
    """Hi-C mapped with bowtie2, as tinymapper did by default before 0.15.0."""
    output = TESTS_RESULTS_DIR / "hic_bowtie2"
    hicstuff = "--mapping iterative --duplicates --filter --plot --no-cleanup"
    result = _run(
        [
            "-m",
            "HiC",
            "-s",
            _sample("testHiC"),
            "-g",
            _genome("R64-1-1/R64-1-1"),
            "--binning",
            "2000",
            "--restriction",
            "DpnII,HinfI",
            "--hicstuff",
            hicstuff,
        ],
        output,
    )
    assert result.returncode == 0, "HiC (bowtie2) failed"
    sections = _check_run(output, "testHiC", "HiC")
    assert sections["run"]["hicstuff"] == hicstuff
    (hicstuff_log,) = output.glob("testHiC^*.hicstuff_*.log")
    assert "--mapping iterative" in read_header(hicstuff_log)["cmd"]
    assert (output / "matrices" / "testHiC" / "testHiC.report.txt").is_file()
    assert not list((output / "tmp").glob("testHiC^*"))


#: The balancing arguments of each resolution of a .mcool, as cooler balance
#: stores them beside its weights.
_WEIGHTS = """\
import sys

import h5py

with h5py.File(sys.argv[1], "r") as mcool:
    for resolution, group in mcool["resolutions"].items():
        attrs = group["bins"]["weight"].attrs
        print(resolution, bool(attrs["cis_only"]), int(attrs["min_nnz"]), int(attrs["mad_max"]))
"""


@requires_env
def test_hic_balance():
    """--balance reaches cooler balance, as hicstuff's --balancing-args: each
    resolution of the .mcool is balanced with its arguments."""
    output = TESTS_RESULTS_DIR / "hic_balance"
    result = _run(
        [
            "-m",
            "HiC",
            "-s",
            _sample("testHiC"),
            "-g",
            _genome("R64-1-1/R64-1-1"),
            "--binning",
            "2000",
            "--restriction",
            "DpnII,HinfI",
            "--balance",
            "--cis-only --min-nnz 3 --mad-max 7",
        ],
        output,
    )
    assert result.returncode == 0, "HiC (--balance) failed"
    (hicstuff_log,) = output.glob("testHiC^*.hicstuff_*.log")
    assert "--balancing-args" in read_header(hicstuff_log)["cmd"]
    # The contact map, not its orientation maps (hicstuff 4.3.0 or newer),
    # which are not balanced
    (mcool,) = [
        path
        for path in (output / "matrices" / "testHiC").glob("*.mcool")
        if not path.name.endswith((".same_strand.mcool", ".inward.mcool", ".outward.mcool"))
    ]
    weights = subprocess.run(
        _in_env(["python", "-c", _WEIGHTS, str(mcool)]),
        capture_output=True,
        text=True,
        check=True,
        timeout=120,
    )
    rows = [line.split()[1:] for line in weights.stdout.splitlines()]
    assert rows
    assert all(row == ["True", "3", "7"] for row in rows)


@requires_env
def test_dry_run():
    """A dry run lists its commands in its log, and writes no report."""
    output = TESTS_RESULTS_DIR / "dry_run"
    result = _run(
        ["-m", "ChIP", "-s", _sample("testChIP"), "-g", _genome("R64-1-1/R64-1-1"), "--dry-run"],
        output,
    )
    assert result.returncode == 0, "dry run failed"
    log = _newest_log(output, "testChIP")
    assert read_header(log)["dry-run"] == "true"
    text = log.read_text()
    assert " :: INFO :: [EXEC] bwa-mem2 mem " in text
    assert re.search(r"nothing written \(dry run\) after \d+h \d+m \d+s\n$", text)
    assert not list(output.glob("*.report*"))


def _without_date(report: str) -> str:
    """A report.txt, but for when it was written."""
    return re.sub(r"(?m)^written .*$", "written", report)


@requires_env
def test_report_command():
    """tinymapper-report writes a run's report again, from its outputs: the
    same report, and no log."""
    from click.testing import CliRunner

    from tinymapper.cli import report

    output = TESTS_RESULTS_DIR / "chip_with_input"
    txt = output / "testChIP.report.txt"
    if not txt.is_file():
        pytest.skip("needs the run of test_chip_with_input")
    before = txt.read_text()
    logs = sorted((output / "logs").iterdir())

    refused = CliRunner().invoke(report, [str(output)])
    assert refused.exit_code == 1
    assert "--force" in refused.output

    result = CliRunner().invoke(report, [str(output), "--force"])
    assert result.exit_code == 0, result.output
    assert _without_date(txt.read_text()) == _without_date(before)
    assert sorted((output / "logs").iterdir()) == logs


#: The setting that folds the rows of MultiQC's own hicstuff module, named
#: after hicstuff's prefix, <sample>^<hash>, into the sample's row
#: (docs/formats.md, "MultiQC").
MULTIQC_CONFIG = """\
extra_fn_clean_exts:
  - type: regex
    pattern: '\\^.*'
"""


@requires_env
def test_multiqc_merges_the_rows(tmp_path):
    """MultiQC reads the runs' reports and the statistics of samtools, MACS3
    and hicstuff, each under the sample's name: one row a sample."""
    runs = [TESTS_RESULTS_DIR / name for name in ("chip_with_input", "atac_paired", "hic")]
    if not all((run / "logs").is_dir() for run in runs):
        pytest.skip("needs the runs of the ChIP-seq, ATAC-seq and Hi-C tests")
    if not _USE_ENV and shutil.which("multiqc") is None:
        pytest.skip("needs MultiQC, which the conda environment holds")
    config = tmp_path / "multiqc_config.yaml"
    config.write_text(MULTIQC_CONFIG)
    report = TESTS_RESULTS_DIR / "multiqc"
    subprocess.run(
        _in_env(
            [
                "multiqc",
                "--force",
                "--config",
                str(config),
                "--outdir",
                str(report),
                *(str(run) for run in runs),
            ]
        ),
        check=True,
        cwd=str(REPO_ROOT),
        timeout=600,
    )
    with open(report / "multiqc_data" / "multiqc_general_stats.txt", newline="") as handle:
        rows = {row["Sample"]: row for row in csv.DictReader(handle, delimiter="\t")}

    def sources(sample: str) -> set[str]:
        return {
            key.split("-")[0] for key, value in rows[sample].items() if value and key != "Sample"
        }

    chip = {"custom_content_tinymapper", "samtools_stats", "samtools_flagstat", "macs2"}
    assert chip <= sources("testChIP")
    assert chip <= sources("testATAC")
    hic = {"custom_content_tinymapper", "custom_content_hicstuff", "hicstuff_hicstuff"}
    assert hic <= sources("testHiC")
    # The ChIP-seq run's peaks, though the Hi-C run's file, read last, has none
    assert rows["testChIP"]["custom_content_tinymapper-frip_pct"]
    assert not [sample for sample in rows if "^" in sample]
