"""Tests for CLI entry point and argument parsing."""

from __future__ import annotations

import pytest
from click.testing import CliRunner

from tinymapper import __version__ as VERSION
from tinymapper.cli import cli


@pytest.fixture
def runner():
    return CliRunner()


def test_help(runner):
    result = runner.invoke(cli, ["--help"])
    assert result.exit_code == 0
    assert "tinyMapper" in result.output
    assert "--mode" in result.output
    assert "--sample" in result.output
    assert "--genome" in result.output


def test_short_help(runner):
    result = runner.invoke(cli, ["-h"])
    assert result.exit_code == 0
    assert "--mode" in result.output


def test_version(runner):
    result = runner.invoke(cli, ["--version"])
    assert result.exit_code == 0
    assert VERSION in result.output


def test_short_version(runner):
    result = runner.invoke(cli, ["-v"])
    assert result.exit_code == 0
    assert VERSION in result.output


def test_missing_required_mode(runner):
    result = runner.invoke(cli, ["--sample", "/x", "--genome", "/y"])
    assert result.exit_code != 0


def test_missing_required_sample(runner):
    result = runner.invoke(cli, ["--mode", "chip", "--genome", "/y"])
    assert result.exit_code != 0


def test_missing_required_genome(runner):
    result = runner.invoke(cli, ["--mode", "chip", "--sample", "/x"])
    assert result.exit_code != 0


def test_invalid_mode(runner):
    result = runner.invoke(cli, ["--mode", "invalid", "--sample", "/x", "--genome", "/y"])
    assert result.exit_code != 0


def test_valid_modes(runner):
    """All seven modes should be accepted (pipeline will fail later on missing files)."""
    for mode in [
        "chip",
        "rna",
        "atac",
        "mnase",
        "hic",
        "shotgun",
        "ChIP",
        "RNA",
        "ATAC",
        "MNase",
        "HiC",
        "microc",
        "MicroC",
    ]:
        result = runner.invoke(
            cli,
            ["--mode", mode, "--sample", "/nonexistent", "--genome", "/nonexistent"],
        )
        # We expect failure (missing files) but NOT an argument-parse failure
        # (exit code 2 is click argument error)
        assert result.exit_code != 2, f"Mode {mode!r} was rejected as invalid"


def test_calibration_without_input_cli_error(runner):
    """CLI should fail with a clear error when --calibration is given without --input."""
    result = runner.invoke(
        cli,
        [
            "--mode",
            "chip",
            "--sample",
            "/reads/JS001",
            "--genome",
            "/g/W303/W303",
            "--calibration",
            "/g/CBS138/CBS138",
        ],
    )
    assert result.exit_code != 0


@pytest.mark.parametrize(
    ("options", "message"),
    [
        (["--restriction", "DpnII"], "not with --restriction DpnII"),
        (["--hicstuff", "--mapping 5spm -e DpnII"], "not with --hicstuff's --enzyme DpnII"),
    ],
)
def test_micro_c_maps_with_mnase_alone(runner, options, message):
    """-m MicroC runs hicstuff with --enzyme mnase, and refuses another enzyme,
    given to --restriction or in --hicstuff, before the run starts."""
    result = runner.invoke(
        cli, ["-m", "MicroC", "-s", "/reads/JS001", "-g", "/g/W303/W303", *options]
    )
    assert result.exit_code == 1
    assert "-m MicroC maps a library digested with MNase" in result.output
    assert message in result.output


def test_dry_run_flag_accepted(runner):
    """--dry-run should be accepted (pipeline still fails on missing files)."""
    result = runner.invoke(
        cli,
        [
            "--mode",
            "chip",
            "--sample",
            "/nonexistent",
            "--genome",
            "/nonexistent",
            "--dry-run",
        ],
    )
    # exit code 2 = click arg parse error (not acceptable); 0 or 1 ok
    assert result.exit_code != 2


def test_keepintermediate_flag_accepted(runner):
    result = runner.invoke(
        cli,
        [
            "--mode",
            "chip",
            "--sample",
            "/nonexistent",
            "--genome",
            "/nonexistent",
            "--keepIntermediate",
        ],
    )
    assert result.exit_code != 2


def test_umi_flag_accepted(runner):
    result = runner.invoke(
        cli,
        ["--mode", "chip", "--sample", "/nonexistent", "--genome", "/nonexistent", "--umi"],
    )
    assert result.exit_code != 2
    assert "--umi" in runner.invoke(cli, ["--help"]).output


def test_umi_is_refused_with_duplicates(runner):
    result = runner.invoke(
        cli,
        [
            "--mode",
            "chip",
            "--sample",
            "/nonexistent",
            "--genome",
            "/nonexistent",
            "--umi",
            "--duplicates",
        ],
    )
    assert result.exit_code == 1
    assert "--umi removes the duplicates by UMI, and --duplicates keeps them" in result.output


def test_duplicates_flag_accepted(runner):
    result = runner.invoke(
        cli,
        [
            "--mode",
            "chip",
            "--sample",
            "/nonexistent",
            "--genome",
            "/nonexistent",
            "--duplicates",
        ],
    )
    assert result.exit_code != 2


@pytest.mark.parametrize(
    "short,long,value",
    [
        ("-m", "--mode", "chip"),
        ("-s", "--sample", "/reads/JS001"),
        ("-g", "--genome", "/g/W303/W303"),
        ("-t", "--threads", "16"),
        ("-o", "--output", "/tmp/results"),
    ],
)
def test_short_flags_accepted(runner, short, long, value):
    """All short-form flags defined in tinyMapper.sh should work."""
    args_short = [short, value, "--mode", "chip", "--sample", "/x", "--genome", "/y"]
    args_long = [long, value, "--mode", "chip", "--sample", "/x", "--genome", "/y"]
    for args in [args_short, args_long]:
        result = runner.invoke(cli, args)
        assert result.exit_code != 2, f"Flag {args[0]!r} was rejected: {result.output}"
