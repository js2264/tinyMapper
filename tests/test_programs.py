"""The programs a run runs, which its log names with their paths and versions
(tinymapper._programs)."""

from __future__ import annotations

import logging
import os
import subprocess

import pytest

from tinymapper import _programs
from tinymapper._programs import (
    check_samtools,
    log_programs,
    parse_version,
    program_version,
    required_programs,
    run_programs,
    version_numbers,
)
from tinymapper.models import JobSpec

# ------------------------------------------------------------------ #
#  Which programs                                                      #
# ------------------------------------------------------------------ #

_DEEPTOOLS = ["bwa-mem2", "samtools", "bamCoverage"]
_HIC = ["hicstuff", "samtools", "bedtools", "bedGraphToBigWig"]


@pytest.fixture(autouse=True)
def no_aligner_backend(monkeypatch):
    """hicstuff's own choice of bwa, which this variable would change."""
    monkeypatch.delenv("HICSTUFF_ALIGNER_BACKEND", raising=False)


def _spec(mode, **kwargs):
    return JobSpec(mode=mode, sample="/reads/JS001", genome="/g/W303/W303", **kwargs)


@pytest.mark.parametrize(
    ("mode", "required"),
    [
        ("chip", [*_DEEPTOOLS, "macs3"]),
        ("atac", [*_DEEPTOOLS, "macs3"]),
        ("mnase", _DEEPTOOLS),
        ("shotgun", _DEEPTOOLS),
        ("rna", ["STAR", "samtools", "bamCoverage"]),
        ("hic", _HIC),
        ("microc", _HIC),
    ],
)
def test_the_programs_a_run_cannot_start_without(mode, required):
    assert required_programs(_spec(mode)) == required


@pytest.mark.parametrize(
    ("mode", "kwargs", "paired", "programs"),
    [
        ("chip", {}, True, [*_DEEPTOOLS, "macs3"]),
        ("chip", {"input": "/reads/JS002"}, False, [*_DEEPTOOLS, "macs3", "bamCompare"]),
        # hicstuff calls the nucleosomes of paired-end reads only
        ("mnase", {}, True, [*_DEEPTOOLS, "hicstuff"]),
        ("mnase", {}, False, _DEEPTOOLS),
        ("rna", {}, False, ["STAR", "samtools", "bamCoverage"]),
        # hicstuff may align with pybwa in mapping mode 5spm, the default
        ("hic", {}, True, [*_HIC, "juicer_tools"]),
        ("microc", {}, True, [*_HIC, "juicer_tools"]),
        (
            "hic",
            {"hicstuff_opts": "--mapping 5spm --aligner-backend binary --duplicates"},
            True,
            [*_HIC, "bwa", "juicer_tools"],
        ),
        ("hic", {"hicstuff_opts": "--mapping iterative"}, True, [*_HIC, "bowtie2", "juicer_tools"]),
    ],
)
def test_the_programs_a_run_runs(mode, kwargs, paired, programs):
    assert run_programs(_spec(mode, **kwargs), paired) == programs


# ------------------------------------------------------------------ #
#  Their versions                                                      #
# ------------------------------------------------------------------ #


@pytest.mark.parametrize(
    ("output", "version"),
    [
        ("samtools 1.21\nUsing htslib 1.21\nCopyright (C) 2024 Genome Research Ltd.\n", "1.21"),
        ("/opt/envs/tm/bin/bowtie2-align-s version 2.5.4\n64-bit\n", "2.5.4"),
        (
            "\nProgram: bwa (alignment via Burrows-Wheeler transformation)\n"
            "Version: 0.7.18-r1243-dirty\nContact: Heng Li\n",
            "0.7.18-r1243-dirty",
        ),
        ("2.2.1\n", "2.2.1"),
        ("2.7.11b\n", "2.7.11b"),
        ("bamCoverage 3.5.6\n", "3.5.6"),
        ("macs3 3.1.0\n", "3.1.0"),
        ("hicstuff, version 4.3.0\n", "4.3.0"),
        ("cooler, version 0.10.2.\n", "0.10.2"),
        ("bedtools v2.31.1\n", "2.31.1"),
        (
            "bedGraphToBigWig v 2.10 - Convert a bedGraph file to bigWig format.\n"
            "usage:\n   bedGraphToBigWig in.bedGraph chrom.sizes out.bw\n",
            "2.10",
        ),
        ("bedGraphToBigWig v 4 - Convert a bedGraph file to bigWig format.\n", "4"),
        ("Juicer Tools Version 1.22.01\n", "1.22.01"),
        ("2.28-r1209\n", "2.28-r1209"),
        ("usage: tool [options] <in.bam>\n", None),
        ("", None),
    ],
)
def test_the_version_a_program_prints(output, version):
    assert parse_version(output) == version


@pytest.fixture
def bin_dir(tmp_path, monkeypatch):
    """A directory first on the PATH, where write puts a shell script."""
    directory = tmp_path / "bin"
    directory.mkdir()
    monkeypatch.setenv("PATH", f"{directory}{os.pathsep}{os.environ.get('PATH', '')}")
    return directory


def _program(bin_dir, name, body):
    script = bin_dir / name
    script.write_text(f"#!/bin/sh\n{body}\n")
    script.chmod(0o755)
    return str(script)


def test_a_program_is_asked_its_version(bin_dir):
    samtools = _program(bin_dir, "samtools", '[ "$1" = --version ] && echo "samtools 1.21"')
    assert program_version("samtools", samtools) == "1.21"
    # bwa-mem2 says which executable it launches, on stderr, before its version
    bwa_mem2 = _program(
        bin_dir,
        "bwa-mem2",
        "echo 'Looking to launch executable \"/x/bwa-mem2.avx2\", simd = .avx2' >&2\n"
        '[ "$1" = version ] && echo 2.2.1',
    )
    assert program_version("bwa-mem2", bwa_mem2) == "2.2.1"
    # bwa, without arguments, prints its usage on stderr, and fails
    bwa = _program(
        bin_dir,
        "bwa",
        '[ "$#" = 0 ] && printf "\\nProgram: bwa\\nVersion: 0.7.18-r1243\\n" >&2\nexit 1',
    )
    assert program_version("bwa", bwa) == "0.7.18-r1243"


@pytest.mark.parametrize(
    ("version", "numbers"),
    [
        ("1.16.1", (1, 16, 1)),
        ("1.24", (1, 24)),
        ("2.7.11b", (2, 7, 11)),
        ("0.7.18-r1243", (0, 7, 18)),
        (None, None),
        ("", None),
        ("unknown", None),
    ],
)
def test_the_numbers_of_a_version(version, numbers):
    assert version_numbers(version) == numbers


@pytest.mark.parametrize(
    ("printed", "refused"),
    [
        ("samtools 1.15.1", True),
        ("samtools 1.9", True),
        ("samtools 1.16.1", False),
        ("samtools 1.24", False),
        ("samtools", False),
    ],
)
def test_umi_needs_a_samtools_whose_markdup_tells_umis(bin_dir, printed, refused):
    """samtools 1.15.1 and older have no markdup --barcode-rgx: a run with
    --umi stops before it starts, naming the samtools it found; versions are
    compared as numbers (1.9 is older than 1.16). One that tells no version
    runs."""
    _program(bin_dir, "samtools", f'[ "$1" = --version ] && echo "{printed}"')
    umi = _spec("chip", umi=True)
    if refused:
        version = printed.split()[1].replace(".", r"\.")
        with pytest.raises(
            RuntimeError,
            match=rf"samtools {version} cannot tell duplicates by UMI \(--umi\): its markdup has "
            r"no --barcode-rgx, which samtools 1\.16 added",
        ):
            check_samtools(umi)
    else:
        check_samtools(umi)
    # Without --umi, or in a dry run, which runs no program, samtools is not asked
    check_samtools(_spec("chip"))
    check_samtools(_spec("chip", umi=True, dry_run=True))


def test_umi_with_no_samtools_is_left_to_the_check_of_the_programs(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    check_samtools(_spec("chip", umi=True))


def test_a_program_that_tells_no_version(bin_dir, monkeypatch):
    assert program_version("quiet", _program(bin_dir, "quiet", "exit 0")) is None
    assert program_version("missing", str(bin_dir / "missing")) is None
    monkeypatch.setattr(_programs, "VERSION_TIMEOUT", 0.2)
    assert program_version("slow", _program(bin_dir, "slow", "exec sleep 5")) is None


# ------------------------------------------------------------------ #
#  The log                                                             #
# ------------------------------------------------------------------ #


def _which(found):
    return lambda name: f"/env/bin/{name}" if name in found else None


def test_a_run_logs_its_programs_paths_and_versions(monkeypatch, caplog):
    caplog.set_level(logging.INFO, logger="tinymapper")
    monkeypatch.setattr(_programs.shutil, "which", _which({"bwa-mem2", "samtools", "bamCoverage"}))
    versions = {"bwa-mem2": "2.2.1", "samtools": "1.21"}
    monkeypatch.setattr(_programs, "program_version", lambda name, path: versions.get(name))
    log_programs(_spec("shotgun"), paired=True)
    assert caplog.messages == [
        "bwa-mem2: /env/bin/bwa-mem2 (version 2.2.1)",
        "samtools: /env/bin/samtools (version 1.21)",
        "bamCoverage: /env/bin/bamCoverage (version unknown)",
    ]


def test_a_dry_run_logs_its_programs_paths_alone(monkeypatch, caplog):
    """A dry run runs no program, not even to ask its version; a program the
    run can do without, not on the PATH, is not named."""
    caplog.set_level(logging.INFO, logger="tinymapper")
    monkeypatch.setattr(_programs.shutil, "which", _which({*_HIC, "bwa"}))

    def run(*args, **kwargs):
        raise AssertionError("a dry run runs no program")

    monkeypatch.setattr(subprocess, "run", run)
    spec = _spec("hic", hicstuff_opts="-m 5spm --aligner-backend binary", dry_run=True)
    log_programs(spec, paired=True)
    assert caplog.messages == [f"{name}: /env/bin/{name}" for name in [*_HIC, "bwa"]]


def test_no_program_on_the_path_logs_nothing(monkeypatch, caplog):
    caplog.set_level(logging.INFO, logger="tinymapper")
    monkeypatch.setattr(_programs.shutil, "which", _which(set()))
    log_programs(_spec("chip"), paired=True)
    assert caplog.messages == []
