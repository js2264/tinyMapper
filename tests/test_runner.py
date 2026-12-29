"""Tests for TinyMapperRunner validation and FASTQ resolution."""

from __future__ import annotations

import gzip
import re
import shlex
from pathlib import Path
from unittest.mock import patch

import pytest

from tinymapper._umi import UMI_REGEX
from tinymapper.models import JobSpec
from tinymapper.runner import TinyMapperRunner

# ------------------------------------------------------------------ #
#  Fixtures                                                          #
# ------------------------------------------------------------------ #


@pytest.fixture
def tmp_outdir(tmp_path):
    return tmp_path / "results"


@pytest.fixture
def chip_spec(tmp_outdir):
    return JobSpec(
        mode="chip",
        sample="/reads/JS001",
        genome="/genome/W303/W303",
        output=tmp_outdir,
        hash="TSTRUN",
        dry_run=True,
    )


# ------------------------------------------------------------------ #
#  _setup_dirs                                                         #
# ------------------------------------------------------------------ #


def test_setup_dirs_creates_structure(chip_spec):
    runner = TinyMapperRunner(chip_spec)
    runner._setup_dirs()
    outdir = chip_spec.output
    assert (outdir / "bam/genome").is_dir()
    assert (outdir / "bam/spikein").is_dir()
    assert (outdir / "tracks").is_dir()
    assert (outdir / "logs").is_dir()
    assert (outdir / "stats").is_dir()


def test_setup_dirs_creates_sample_subdir(chip_spec):
    runner = TinyMapperRunner(chip_spec)
    runner._setup_dirs()
    assert (chip_spec.output / "bam/genome/JS001").is_dir()


# ------------------------------------------------------------------ #
#  _resolve_fastq                                                      #
# ------------------------------------------------------------------ #


def test_resolve_fastq_primary_pattern(tmp_path):
    r1 = tmp_path / "JS001_R1.fq.gz"
    r2 = tmp_path / "JS001_R2.fq.gz"
    r1.touch()
    r2.touch()
    found_r1, found_r2 = TinyMapperRunner._resolve_fastq(str(tmp_path / "JS001"), "sample")
    assert found_r1 == r1
    assert found_r2 == r2


def test_resolve_fastq_fastq_gz_pattern(tmp_path):
    r1 = tmp_path / "JS001_R1.fastq.gz"
    r2 = tmp_path / "JS001_R2.fastq.gz"
    r1.touch()
    r2.touch()
    found_r1, found_r2 = TinyMapperRunner._resolve_fastq(str(tmp_path / "JS001"), "sample")
    assert found_r1 == r1
    assert found_r2 == r2


def test_resolve_fastq_end_pattern(tmp_path):
    r1 = tmp_path / "JS001.end1.fq.gz"
    r2 = tmp_path / "JS001.end2.fq.gz"
    r1.touch()
    r2.touch()
    found_r1, found_r2 = TinyMapperRunner._resolve_fastq(str(tmp_path / "JS001"), "sample")
    assert found_r1 == r1
    assert found_r2 == r2


def test_resolve_fastq_not_found_raises(tmp_path):
    with pytest.raises(FileNotFoundError, match="Sample"):
        TinyMapperRunner._resolve_fastq(str(tmp_path / "JS001"), "sample")


def test_resolve_fastq_illumina_sXX_pattern(tmp_path):
    r1 = tmp_path / "JS001_S1_R1_001.fastq.gz"
    r2 = tmp_path / "JS001_S1_R2_001.fastq.gz"
    r1.touch()
    r2.touch()
    found_r1, found_r2 = TinyMapperRunner._resolve_fastq(str(tmp_path / "JS001"), "sample")
    assert found_r1 == r1
    assert found_r2 == r2


# ------------------------------------------------------------------ #
#  _validate_tools                                                     #
# ------------------------------------------------------------------ #


def test_validate_tools_missing_raises(chip_spec):
    runner = TinyMapperRunner(chip_spec)
    with patch("shutil.which", return_value=None) and pytest.raises(
        RuntimeError, match="not found in PATH"
    ):
        runner._validate_tools()


def test_validate_tools_passes_when_available(chip_spec):
    runner = TinyMapperRunner(chip_spec)
    with patch("shutil.which", return_value="/usr/bin/fake"):
        runner._validate_tools()  # should not raise


def test_validate_tools_refuses_umi_with_a_samtools_older_than_1_16(chip_spec):
    """Before the run maps anything: its markdup would have no --barcode-rgx."""
    runner = TinyMapperRunner(chip_spec.model_copy(update={"umi": True, "dry_run": False}))
    with (
        patch("shutil.which", return_value="/usr/bin/fake"),
        patch("tinymapper._programs.program_version", return_value="1.15.1"),
        pytest.raises(RuntimeError, match=r"samtools 1\.15\.1 cannot tell duplicates by UMI"),
    ):
        runner._validate_tools()
    with (
        patch("shutil.which", return_value="/usr/bin/fake"),
        patch("tinymapper._programs.program_version", return_value="1.16.1"),
    ):
        runner._validate_tools()


# ------------------------------------------------------------------ #
#  Runner.run() with dry_run=True                                      #
# ------------------------------------------------------------------ #


def test_run_dry_run_returns_zero(tmp_path):
    """In dry-run mode the pipeline should succeed even without real files."""
    r1 = tmp_path / "JS001_R1.fq.gz"
    r2 = tmp_path / "JS001_R2.fq.gz"
    r1.touch()
    r2.touch()

    # Provide a minimal "genome" prefix with fake bwa-mem2 + fa + chrom.sizes
    genome_dir = tmp_path / "genome"
    genome_dir.mkdir()
    genome_prefix = genome_dir / "W303"
    for ext in [
        ".fa",
        ".fa.fai",
        ".chrom.sizes",
        ".fa.0123",
        ".fa.bwt.2bit.64",
        ".fa.amb",
        ".fa.ann",
        ".fa.pac",
    ]:
        Path(str(genome_prefix) + ext).touch()

    outdir = tmp_path / "results"
    spec = JobSpec(
        mode="chip",
        sample=str(tmp_path / "JS001"),
        genome=str(genome_prefix),
        output=outdir,
        dry_run=True,
    )

    with patch("shutil.which", return_value="/usr/bin/fake"):
        runner = TinyMapperRunner(spec)
        exit_code = runner.run()

    assert exit_code == 0
    assert (outdir / "logs").is_dir()


def _make_genome_dir(tmp_path: Path, name: str = "W303") -> Path:
    """Create a minimal fake genome index and return the prefix."""
    genome_dir = tmp_path / "genome"
    genome_dir.mkdir(exist_ok=True)
    prefix = genome_dir / name
    for ext in [
        ".fa",
        ".fa.fai",
        ".chrom.sizes",
        ".fa.0123",
        ".fa.bwt.2bit.64",
        ".fa.amb",
        ".fa.ann",
        ".fa.pac",
    ]:
        Path(str(prefix) + ext).touch()
    return prefix


# ------------------------------------------------------------------ #
#  Single-end / as-single-end validation                               #
# ------------------------------------------------------------------ #


def test_run_se_without_extend_reads_raises(tmp_path):
    """Single-end reads without --extend-reads should error for non-RNA modes."""
    r1 = tmp_path / "JS001_R1.fq.gz"
    r1.touch()
    genome_prefix = _make_genome_dir(tmp_path)
    spec = JobSpec(
        mode="chip",
        sample=str(tmp_path / "JS001"),
        genome=str(genome_prefix),
        output=tmp_path / "results",
        dry_run=True,
    )
    with patch("shutil.which", return_value="/usr/bin/fake"):
        runner = TinyMapperRunner(spec)
        exit_code = runner.run()
    assert exit_code == 1


def test_run_se_with_extend_reads_ok(tmp_path):
    """Single-end chip with --extend-reads set should not raise during validation."""
    r1 = tmp_path / "JS001_R1.fq.gz"
    r1.touch()
    genome_prefix = _make_genome_dir(tmp_path)
    spec = JobSpec(
        mode="chip",
        sample=str(tmp_path / "JS001"),
        genome=str(genome_prefix),
        output=tmp_path / "results",
        extend_reads_len=200,
        dry_run=True,
    )
    with patch("shutil.which", return_value="/usr/bin/fake"):
        runner = TinyMapperRunner(spec)
        exit_code = runner.run()
    assert exit_code == 0


def test_run_shotgun_as_single_end_without_extend_reads_raises(tmp_path):
    """--as-single-end shotgun without --extend-reads should error."""
    r1 = tmp_path / "JS001_R1.fq.gz"
    r2 = tmp_path / "JS001_R2.fq.gz"
    r1.touch()
    r2.touch()
    genome_prefix = _make_genome_dir(tmp_path)
    spec = JobSpec(
        mode="shotgun",
        sample=str(tmp_path / "JS001"),
        genome=str(genome_prefix),
        output=tmp_path / "results",
        as_single_end=True,
        dry_run=True,
    )
    with patch("shutil.which", return_value="/usr/bin/fake"):
        runner = TinyMapperRunner(spec)
        exit_code = runner.run()
    assert exit_code == 1


def test_run_shotgun_paired_end_default_ok(tmp_path):
    """Default paired-end shotgun (no --as-single-end) needs no --extend-reads."""
    r1 = tmp_path / "JS001_R1.fq.gz"
    r2 = tmp_path / "JS001_R2.fq.gz"
    r1.touch()
    r2.touch()
    genome_prefix = _make_genome_dir(tmp_path)
    spec = JobSpec(
        mode="shotgun",
        sample=str(tmp_path / "JS001"),
        genome=str(genome_prefix),
        output=tmp_path / "results",
        dry_run=True,
    )
    with patch("shutil.which", return_value="/usr/bin/fake"):
        runner = TinyMapperRunner(spec)
        exit_code = runner.run()
    assert exit_code == 0


# ------------------------------------------------------------------ #
#  Generated commands (dry-run)                                        #
# ------------------------------------------------------------------ #

_TRACK_TOOLS = ("bamCoverage ", "bamCompare ")

# Pipeline configurations whose tracks are built with deepTools.
_CONFIGS = {
    "chip-pe-input": {"mode": "chip", "with_input": True},
    "chip-pe-calibration": {"mode": "chip", "with_input": True, "with_calibration": True},
    "chip-se-input": {"mode": "chip", "paired": False, "with_input": True, "extend_reads_len": 200},
    "atac-pe": {"mode": "atac"},
    "atac-se": {"mode": "atac", "paired": False, "extend_reads_len": 200},
    "mnase-pe": {"mode": "mnase"},
    "mnase-se": {"mode": "mnase", "paired": False, "extend_reads_len": 200},
    "shotgun-pe": {"mode": "shotgun"},
    "shotgun-se": {"mode": "shotgun", "paired": False, "extend_reads_len": 200},
    "shotgun-as-se": {"mode": "shotgun", "as_single_end": True, "extend_reads_len": 200},
    "rna-pe": {"mode": "rna"},
    "rna-se": {"mode": "rna", "paired": False},
}
_SINGLE_END_CONFIGS = [
    "chip-se-input",
    "atac-se",
    "mnase-se",
    "shotgun-se",
    "shotgun-as-se",
    "rna-se",
]
# Configurations without upstream duplicate removal (duplicates are flagged instead).
_FLAGGING_CONFIGS = [*_SINGLE_END_CONFIGS, "rna-pe"]


def _dry_run_commands(
    tmp_path: Path,
    mode: str,
    *,
    paired: bool = True,
    with_input: bool = False,
    with_calibration: bool = False,
    **spec_kwargs,
) -> list[str]:
    """Dry-run *mode* on empty placeholder files and return the commands it logs."""
    reads = tmp_path / "reads"
    reads.mkdir(exist_ok=True)
    for name in ["JS001", "JS002"] if with_input else ["JS001"]:
        (reads / f"{name}_R1.fq.gz").touch()
        if paired:
            (reads / f"{name}_R2.fq.gz").touch()
    genome_prefix = _make_genome_dir(tmp_path)
    (genome_prefix / "STAR").mkdir(parents=True, exist_ok=True)  # RNA index directory
    spec = JobSpec(
        mode=mode,
        sample=str(reads / "JS001"),
        input=str(reads / "JS002") if with_input else "",
        calibration=str(_make_genome_dir(tmp_path, "CBS138")) if with_calibration else "",
        genome=str(genome_prefix),
        output=tmp_path / "results",
        hash="TSTRUN",
        dry_run=True,
        **spec_kwargs,
    )
    with patch("shutil.which", return_value="/usr/bin/fake"):
        runner = TinyMapperRunner(spec)
        assert runner.run() == 0
    log = runner.paths.logfile.read_text()
    return [match[1] for line in log.splitlines() if (match := _EXEC.match(line))]


#: A command the run logs: ``<date> :: INFO :: [EXEC] <command>``.
_EXEC = re.compile(r"^\S+ :: INFO :: \[EXEC\] (.*)$")


def _track_commands(cmds: list[str]) -> list[str]:
    return [c for c in cmds if c.startswith(_TRACK_TOOLS)]


@pytest.mark.parametrize("config", list(_CONFIGS))
def test_tracks_skip_duplicates_marked_upstream(tmp_path, config):
    """deepTools >= 4.0 has no --ignoreDuplicates: duplicates go through samtools markdup first."""
    cmds = _dry_run_commands(tmp_path, **_CONFIGS[config])
    tracks = _track_commands(cmds)
    assert tracks
    first_track = cmds.index(tracks[0])
    assert any("samtools markdup" in c for c in cmds[:first_track])
    for cmd in tracks:
        assert "--ignoreDuplicates" not in cmd
        assert "--samFlagExclude 1024" in cmd


@pytest.mark.parametrize("config", _FLAGGING_CONFIGS)
def test_single_end_and_rna_flag_duplicates_without_removing(tmp_path, config):
    """Without upstream removal, reads are kept in the BAM and only flagged as duplicates."""
    cmds = _dry_run_commands(tmp_path, **_CONFIGS[config])
    markdup = [c for c in cmds if "samtools markdup" in c]
    assert markdup
    for cmd in markdup:
        assert " -r " not in cmd.split("samtools markdup", 1)[1]


@pytest.mark.parametrize("config", _FLAGGING_CONFIGS)
def test_keep_duplicates_skips_flagging_and_exclusion(tmp_path, config):
    cmds = _dry_run_commands(tmp_path, **_CONFIGS[config], keep_duplicates=True)
    assert not any("samtools markdup" in c for c in cmds)
    assert not any("--samFlagExclude" in c for c in _track_commands(cmds))


@pytest.mark.parametrize("config", _SINGLE_END_CONFIGS)
def test_no_bare_extend_reads_on_single_end(tmp_path, config):
    """deepTools cannot infer a fragment length from single-end reads."""
    for cmd in _track_commands(_dry_run_commands(tmp_path, **_CONFIGS[config])):
        assert not re.search(r"--extendReads(?!\s+\d)", cmd), cmd


def test_single_end_chip_input_compare_tracks_use_fragment_length(tmp_path):
    cmds = _dry_run_commands(tmp_path, **_CONFIGS["chip-se-input"])
    compare = [c for c in cmds if c.startswith("bamCompare ")]
    assert len(compare) == 2
    for cmd in compare:
        assert "--extendReads 200 " in cmd


def test_single_end_rna_stranded_tracks(tmp_path):
    """Without --extend-reads, single-end RNA tracks are not extended at all."""
    tracks = _track_commands(_dry_run_commands(tmp_path, **_CONFIGS["rna-se"]))
    assert len(tracks) == 3
    assert not any("--extendReads" in c for c in tracks)


def test_single_end_rna_stranded_tracks_with_extend_reads(tmp_path):
    tracks = _track_commands(
        _dry_run_commands(tmp_path, **_CONFIGS["rna-se"], extend_reads_len=150)
    )
    stranded = [c for c in tracks if "--filterRNAstrand" in c]
    assert len(stranded) == 2
    for cmd in stranded:
        assert "--extendReads 150 " in cmd


# ------------------------------------------------------------------ #
#  --umi (dry-run)                                                     #
# ------------------------------------------------------------------ #

#: samtools markdup's option that tells duplicates by UMI.
_UMI_OPTION = f"--barcode-rgx {shlex.quote(UMI_REGEX)} "


@pytest.mark.parametrize("config", [*_CONFIGS, "hic", "microc"])
def test_umi_tells_duplicates_by_umi_in_every_markdup(tmp_path, config):
    """With --umi, every samtools markdup of a run, those that remove the
    duplicates and those that flag them, reads the UMI at the end of the read
    names; without it, none does."""
    kwargs = _CONFIGS.get(config, {"mode": config})
    runs = {name: tmp_path / name for name in ("umi", "coordinates")}
    for run in runs.values():
        run.mkdir()
    markdup = [c for c in _dry_run_commands(runs["umi"], **kwargs, umi=True) if "markdup" in c]
    assert markdup
    for cmd in markdup:
        assert _UMI_OPTION in cmd.split("samtools markdup", 1)[1]
    without = _dry_run_commands(runs["coordinates"], **kwargs)
    assert not any("--barcode-rgx" in c for c in without)


@pytest.mark.parametrize("mode", ["hic", "microc"])
def test_umi_is_given_to_hicstuff(tmp_path, mode):
    """hicstuff pipeline removes the PCR duplicates of the pairs by UMI: its
    final pairs are those without them."""
    cmds = _dry_run_commands(tmp_path, mode, umi=True)
    (pipeline,) = [c for c in cmds if c.startswith("hicstuff pipeline ")]
    assert shlex.split(pipeline).count("--umi") == 1
    (distancelaw,) = [c for c in cmds if c.startswith("hicstuff distancelaw ")]
    assert ".valid_idx_pcrfree.pairs.gz" in distancelaw


@pytest.mark.parametrize("config", ["chip-pe-input", "chip-pe-calibration", "atac-pe"])
def test_umi_peaks_keep_every_pair_markdup_kept(tmp_path, config):
    """macs3 keeps one pair at each position by default: with --umi, it keeps
    every pair of the BAMs, which markdup rid of their duplicates by UMI."""
    cmds = _dry_run_commands(tmp_path, **_CONFIGS[config], umi=True)
    (macs3,) = [c for c in cmds if c.startswith("macs3 callpeak ")]
    assert "--keep-dup all " in macs3
    assert not any("-F 0x400" in c for c in cmds)


@pytest.mark.parametrize("config", ["chip-se-input", "atac-se"])
def test_umi_peaks_of_single_end_reads_leave_out_their_duplicates(tmp_path, config):
    """Single-end BAMs keep their duplicates, flagged, which macs3 reads: with
    --umi, it reads copies without them, removed once it is done."""
    cmds = _dry_run_commands(tmp_path, **_CONFIGS[config], umi=True)
    (macs3,) = [c for c in cmds if c.startswith("macs3 callpeak ")]
    at = cmds.index(macs3)
    copies = [shlex.split(c) for c in cmds[:at] if c.startswith("samtools view") and "0x400" in c]
    assert len(copies) == (2 if "input" in config else 1)
    outputs = [words[words.index("-o") + 1] for words in copies]
    for words, output in zip(copies, outputs, strict=True):
        assert words[words.index("-F") + 1] == "0x400"
        assert output.endswith(".nodup.bam")
        assert f" {output} " in f" {macs3} "
    assert "--keep-dup all " in macs3
    assert cmds[at + 1] == f"rm -f {' '.join(outputs)}"


@pytest.mark.parametrize("config", ["chip-pe-input", "chip-se-input", "atac-pe", "atac-se"])
def test_peaks_without_umi_keep_one_read_at_each_position(tmp_path, config):
    cmds = _dry_run_commands(tmp_path, **_CONFIGS[config])
    (macs3,) = [c for c in cmds if c.startswith("macs3 callpeak ")]
    assert "--keep-dup" not in macs3
    assert not any(".nodup.bam" in c for c in cmds)


def _run_with_reads(
    tmp_path: Path, first_reads: dict[str, str], mode: str = "chip"
) -> tuple[int, str]:
    """Dry-run a mode, ChIP-seq by default, with --umi on FASTQ files whose
    first reads are named as first_reads says, by sample: JS001, and JS002,
    the input. The run's exit code, and its log."""
    reads = tmp_path / "reads"
    reads.mkdir(parents=True)
    for sample, name in first_reads.items():
        for mate in (1, 2):
            with gzip.open(reads / f"{sample}_R{mate}.fq.gz", "wt") as handle:
                handle.write(f"@{name} {mate}:N:0:ACGTACGT\nACGTACGTAC\n+\nIIIIIIIIII\n")
    genome = _make_genome_dir(tmp_path)
    (genome / "STAR").mkdir(parents=True, exist_ok=True)  # RNA index directory
    spec = JobSpec(
        mode=mode,
        sample=str(reads / "JS001"),
        input=str(reads / "JS002") if "JS002" in first_reads else "",
        genome=str(genome),
        output=tmp_path / "results",
        hash="TSTRUN",
        dry_run=True,
        umi=True,
    )
    with patch("shutil.which", return_value="/usr/bin/fake"):
        runner = TinyMapperRunner(spec)
        code = runner.run()
    return code, runner.paths.logfile.read_text()


def test_umi_needs_reads_that_carry_one(tmp_path):
    """--umi checks the first read of each FASTQ file, the input's too, before
    anything is mapped: the run fails when one carries no UMI, and names it."""
    umi = "VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTACGTA"
    bcl_convert = "A00123:8:HV2KTDSXY:1:1101:1000:2000:ACGTAC+TTGANN"
    plain = "VH01234:12:AAAKWNFM5:1:1101:1000:2000"
    code, log = _run_with_reads(tmp_path / "umi", {"JS001": umi, "JS002": bcl_convert})
    assert code == 0, log
    assert "## umi: true" in log
    code, log = _run_with_reads(tmp_path / "input", {"JS001": umi, "JS002": plain})
    assert code == 1
    assert re.search(r"reads of \S+/JS002_R1\.fq\.gz carry none: its first read is named", log)
    assert "[EXEC]" not in log


def test_umi_of_rna_seq_needs_names_star_keeps(tmp_path):
    """STAR cuts read names at their first /: an RNA-seq run whose UMIs come
    after one stops before it maps anything; other modes map them."""
    name = "VH01234:12:AAAKWNFM5:1:1101:1000:2000/1_ACGTACGTA"
    code, log = _run_with_reads(tmp_path / "rna", {"JS001": name}, mode="rna")
    assert code == 1
    assert "STAR cuts read names at their first /" in log
    assert "[EXEC]" not in log
    code, log = _run_with_reads(tmp_path / "chip", {"JS001": name})
    assert code == 0, log


# ------------------------------------------------------------------ #
#  Hi-C (dry-run)                                                      #
# ------------------------------------------------------------------ #


def test_hic_maps_with_bwa_by_default(tmp_path):
    """5spm, the default since 0.15.0: hicstuff builds bwa's index if the
    genome has none, in the run's own temporary directory."""
    cmds = _dry_run_commands(tmp_path, "hic")
    results = tmp_path / "results"
    (pipeline,) = [c for c in cmds if c.startswith("hicstuff pipeline ")]
    assert "--mapping 5spm " in pipeline
    assert "--prefix JS001^TSTRUN " in pipeline
    assert f"--tmpdir {results / 'tmp' / 'JS001^TSTRUN'} " in pipeline
    assert not [c for c in cmds if ".bt2" in c]
    # hicstuff's report, under the sample's name, beside the contact maps
    (report,) = [c for c in cmds if c.startswith("hicstuff report ")]
    assert "--prefix JS001 " in report
    assert f"--outdir {results / 'matrices' / 'JS001'} " in report


def test_hic_copies_the_bwa_index_beside_the_genome(tmp_path):
    from tinymapper.modes.hic import BWA_INDEX

    genome = _make_genome_dir(tmp_path)
    for suffix in BWA_INDEX:
        Path(f"{genome}.fa{suffix}").touch()
    copies = [c for c in _dry_run_commands(tmp_path, "hic") if c.startswith("cp ")]
    assert len(copies) == 1 + len(BWA_INDEX)


def test_hic_mapped_with_bowtie2_needs_its_index(tmp_path):
    options = "--mapping iterative --duplicates --filter --plot --no-cleanup"
    with pytest.raises(AssertionError):
        _dry_run_commands(tmp_path, "hic", hicstuff_opts=options)
    for suffix in (".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"):
        Path(f"{tmp_path / 'genome' / 'W303'}{suffix}").touch()
    cmds = _dry_run_commands(tmp_path, "hic", hicstuff_opts=options)
    assert len([c for c in cmds if c.startswith("cp ") and ".bt2" in c]) == 6


def test_hic_balances_with_the_arguments_of_balance(tmp_path):
    """Without --balance, hicstuff balances with cooler balance's defaults;
    with it, cooler balance takes its arguments."""
    runs = {name: tmp_path / name for name in ("default", "balance")}
    for run in runs.values():
        run.mkdir()
    (default,) = [
        c for c in _dry_run_commands(runs["default"], "hic") if c.startswith("hicstuff pipeline ")
    ]
    assert "--balancing-args" not in default
    cmds = _dry_run_commands(runs["balance"], "hic", balance_opts="--cis-only --min-nnz 3")
    (pipeline,) = [c for c in cmds if c.startswith("hicstuff pipeline ")]
    assert "--balancing-args '--cis-only --min-nnz 3' " in pipeline


# ------------------------------------------------------------------ #
#  The statistics (dry-run)                                            #
# ------------------------------------------------------------------ #


def test_statistics_are_kept_under_the_sample_s_name(tmp_path):
    cmds = _dry_run_commands(tmp_path, **_CONFIGS["chip-pe-input"])
    stats = tmp_path / "results" / "stats"
    for name in ("JS001", "JS002"):
        assert any(c.endswith(f"> {stats / name / name}.flagstat.txt") for c in cmds)
        assert any(c.endswith(f"> {stats / name / name}.stats.txt") for c in cmds)
    counts = [c for c in cmds if c.startswith("samtools view -c ")]
    assert len(counts) == 2
    assert " -L " in counts[1]


def test_rna_counts_the_reads_of_each_stranded_track(tmp_path):
    cmds = _dry_run_commands(tmp_path, **_CONFIGS["rna-pe"])
    forward, reverse = [c for c in cmds if c.startswith("samtools view -c ")]
    assert "-F 0xd04 -e '(flag & 1 && ((flag & 144) == 128 || (flag & 96) == 64))" in forward
    assert "-e '(flag & 1 && ((flag & 144) == 144 || (flag & 96) == 96))" in reverse


def test_macs3_s_name_line_takes_the_sample_s_name(tmp_path):
    from tinymapper._stats import name_peaks, peaks_file

    spec = JobSpec(
        mode="chip", sample="/reads/JS001", genome="/genome/W303", output=tmp_path, hash="TSTRUN"
    )
    xls = peaks_file(spec, "xls")
    xls.parent.mkdir(parents=True)
    content = (
        "# This file is generated by MACS version 3.0.4\n"
        "# name = JS001_genome-W303_TSTRUN\n"
        "# format = BAMPE\n"
        "\n"
        "chr\tstart\tend\n"
    )
    xls.write_text(content)
    name_peaks(spec.model_copy(update={"dry_run": True}))
    assert xls.read_text() == content
    name_peaks(spec)
    assert xls.read_text() == content.replace("JS001_genome-W303_TSTRUN", "JS001")
    name_peaks(spec)
    assert xls.read_text() == content.replace("JS001_genome-W303_TSTRUN", "JS001")


# ------------------------------------------------------------------ #
#  The log                                                             #
# ------------------------------------------------------------------ #


def test_a_run_never_takes_the_log_of_another(tmp_path, monkeypatch):
    """Two runs of a sample that start in the same second: the log is named
    after the second, so the second run starts in the next one."""
    from datetime import datetime

    monkeypatch.setattr("tinymapper.runner.time.sleep", lambda seconds: None)
    for name in ("JS001_R1.fq.gz", "JS001_R2.fq.gz"):
        (tmp_path / name).touch()
    spec = JobSpec(
        mode="shotgun",
        sample=str(tmp_path / "JS001"),
        genome=str(_make_genome_dir(tmp_path)),
        output=tmp_path / "results",
        dry_run=True,
    )
    runner = TinyMapperRunner(spec)
    runner.paths.started = datetime(2026, 1, 1)
    taken = runner.paths.logfile
    taken.parent.mkdir(parents=True)
    taken.write_text("another run's log\n")
    with patch("shutil.which", return_value="/usr/bin/fake"):
        assert runner.run() == 0
    assert taken.read_text() == "another run's log\n"
    assert runner.paths.logfile != taken
    assert runner.paths.logfile.read_text().startswith("## tinymapper: v")


# ------------------------------------------------------------------ #
#  Intermediate files                                                  #
# ------------------------------------------------------------------ #


@pytest.mark.parametrize("keep", [False, True])
def test_a_calibrated_run_removes_its_spike_in_alignments(tmp_path, keep):
    """The alignments of every read to the spike-in genome serve only to find
    the reads it does not hold: a run removes them, unless --keepIntermediate."""
    spec = JobSpec(
        mode="chip",
        sample=str(tmp_path / "reads" / "JS001"),
        input=str(tmp_path / "reads" / "JS002"),
        calibration=str(tmp_path / "genome" / "CBS138"),
        genome=str(tmp_path / "genome" / "W303"),
        output=tmp_path / "results",
        hash="TSTRUN",
        keep_intermediate=keep,
    )
    runner = TinyMapperRunner(spec)
    spikein = tmp_path / "results" / "bam" / "spikein"
    sams = [
        spikein / "JS001" / "JS001^mapped_CBS138^TSTRUN.sam",
        spikein / "JS002" / "JS002^mapped_CBS138^TSTRUN.sam",
    ]
    assert sams == [runner.paths.sample_aligned_calibration, runner.paths.input_aligned_calibration]
    for sam in sams:
        sam.parent.mkdir(parents=True, exist_ok=True)
        sam.touch()
    runner._cleanup_intermediates()
    assert [sam.exists() for sam in sams] == [keep, keep]


# ------------------------------------------------------------------ #
#  MNase-seq: the size window, the 40 bp BAM, the nucleosomes (dry-run) #
# ------------------------------------------------------------------ #


def test_mnase_keeps_its_window_both_included(tmp_path):
    cmds = _dry_run_commands(tmp_path, "mnase")
    (window,) = [c for c in cmds if "| mawk '/^@/" in c]
    assert "sqrt(($9^2)) >= 130 && sqrt(($9^2)) <= 200" in window


def test_mnase_40bp_bam_is_the_central_40_bp_of_each_fragment(tmp_path):
    """Both mates of a fragment, from its start, the position of the mate
    whose TLEN is positive, PNEXT of the other: 40M, TLEN ±40, the mate at
    the same position, without bases, and the 11 mandatory columns alone."""
    cmds = _dry_run_commands(tmp_path, "mnase")
    (cmd,) = [c for c in cmds if '"40M"' in c]
    assert "start = $9 > 0 ? $4 : $8; pos = start + int((size - 40) / 2);" in cmd
    assert 'print $1, $2, $3, pos, $5, "40M", $7, pos, ($9 > 0 ? 40 : -40), "*", "*"' in cmd
    assert "^filtered^40bp^TSTRUN.bam" in cmd


def test_mnase_calls_the_nucleosomes_of_its_window(tmp_path):
    """hicstuff nucleosomes, after the three tracks, on the fragments of the
    window; its positions track takes tinymapper's name for a CPM track."""
    cmds = _dry_run_commands(tmp_path, "mnase", mnase_sizes="140,190")
    results = tmp_path / "results"
    tracks = results / "tracks" / "JS001"
    stem = "JS001^mapped_W303^filtered^140-190^TSTRUN"
    bam = results / "bam" / "genome" / "JS001" / f"{stem}.bam"
    (call,) = [c for c in cmds if c.startswith("hicstuff nucleosomes ")]
    assert call == (
        f"hicstuff nucleosomes --bam {bam} --fragment-sizes 140,190 -o {tracks} -P {stem} --force"
    )
    (move,) = [c for c in cmds if c.startswith("mv ")]
    assert move == (
        f"mv {tracks / f'{stem}.nucleosome_positions.bw'} "
        f"{tracks / f'{stem}.nucleosome_positions.CPM.bw'}"
    )
    last_track = max(i for i, c in enumerate(cmds) if c.startswith("bamCoverage "))
    assert last_track < cmds.index(call) < cmds.index(move)


def test_single_end_mnase_calls_no_nucleosomes(tmp_path):
    cmds = _dry_run_commands(tmp_path, **_CONFIGS["mnase-se"])
    assert not [c for c in cmds if c.startswith("hicstuff ")]


# ------------------------------------------------------------------ #
#  Micro-C (dry-run)                                                   #
# ------------------------------------------------------------------ #


def _log(tmp_path: Path) -> str:
    (log,) = (tmp_path / "results" / "logs").glob("*.log")
    return log.read_text()


@pytest.mark.parametrize("kwargs", [{"mode": "microc"}, {"mode": "hic", "restriction": "MNase"}])
def test_micro_c_runs_hicstuff_with_mnase_and_its_default_shift(tmp_path, kwargs):
    """hicstuff pipeline --enzyme mnase, with the default options but
    --filter, which hicstuff refuses with mnase, and no shift: hicstuff's
    default, 73 bp, is the shift of the map and of the tracks."""
    cmds = _dry_run_commands(tmp_path, **kwargs)
    (pipeline,) = [c for c in cmds if c.startswith("hicstuff pipeline ")]
    assert f"--enzyme {kwargs.get('restriction', 'mnase')} " in pipeline
    assert "--mapping 5spm --duplicates --plot --no-cleanup " in pipeline
    assert "--filter" not in pipeline and "--nucleosome-shift" not in pipeline
    (law,) = [c for c in cmds if c.startswith("hicstuff distancelaw ")]
    assert law.endswith("JS001^TSTRUN.valid_idx_pcrfree.pairs.gz")
    assert "hicstuff pipeline runs without --filter, which it refuses" in _log(tmp_path)


def test_micro_c_with_filter_in_hicstuff_s_options_stops_before_it_starts(tmp_path):
    with pytest.raises(AssertionError):
        _dry_run_commands(tmp_path, "microc", hicstuff_opts="--mapping 5spm --filter -D")
    log = _log(tmp_path)
    assert "Pipeline failed: --hicstuff filters 3C events" in log
    assert "[EXEC]" not in log


def test_micro_c_needs_pairs(tmp_path):
    """As Hi-C: without an R2, it stops before it starts."""
    reads = tmp_path / "reads"
    reads.mkdir()
    (reads / "JS001_R1.fq.gz").touch()
    spec = JobSpec(
        mode="microc",
        sample=str(reads / "JS001"),
        genome=str(_make_genome_dir(tmp_path)),
        output=tmp_path / "results",
        dry_run=True,
    )
    with patch("shutil.which", return_value="/usr/bin/fake"):
        assert TinyMapperRunner(spec).run() == 1
    assert "MicroC mode requires paired-end reads" in _log(tmp_path)


def test_hic_keeps_its_filter(tmp_path):
    """A Hi-C library, digested with restriction enzymes, is filtered. By
    default, hicstuff is given no enzyme: it infers them from the reads."""
    (pipeline,) = [
        c for c in _dry_run_commands(tmp_path, "hic") if c.startswith("hicstuff pipeline ")
    ]
    assert "--enzyme" not in pipeline
    assert "--mapping 5spm --duplicates --filter --plot --no-cleanup " in pipeline
    assert "hicstuff pipeline infers the restriction enzymes from the reads" in _log(tmp_path)


def test_a_dry_run_logs_the_paths_of_its_programs(tmp_path):
    """As tinyMapper.sh did, but without their versions: a dry run runs no
    program."""
    _dry_run_commands(tmp_path, "chip", with_input=True)
    log = _log(tmp_path)
    for program in ("bwa-mem2", "samtools", "bamCoverage", "macs3", "bamCompare"):
        assert f" :: INFO :: {program}: /usr/bin/fake\n" in log
    assert "(version" not in log
    # After the run's first records, before its first command
    assert log.index("errors of the programs:") < log.index("bwa-mem2: /usr/bin/fake")
    assert log.index("bamCompare: /usr/bin/fake") < log.index("[EXEC]")


def test_hic_gives_hicstuff_its_restriction(tmp_path):
    cmds = _dry_run_commands(tmp_path, "hic", restriction="DpnII,HinfI")
    (pipeline,) = [c for c in cmds if c.startswith("hicstuff pipeline ")]
    assert " --enzyme DpnII,HinfI " in pipeline
    assert "--mapping 5spm --duplicates --filter --plot --no-cleanup " in pipeline
    assert "infers the restriction enzymes" not in _log(tmp_path)
