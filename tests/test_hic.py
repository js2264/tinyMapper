"""The Hi-C mode's helpers (tinymapper.modes.hic): the aligner hicstuff runs,
the genome's bwa index, and hicstuff's temporary directory."""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from tinymapper.models import JobSpec
from tinymapper.modes.hic import (
    BWA_INDEX,
    _hicstuff_logs,
    bwa_index_prefix,
    check_hicstuff,
    glob_escape,
    hicstuff_aligner,
    hicstuff_balancing,
    hicstuff_mapping,
    hicstuff_version,
    remove_hicstuff_tmp,
)
from tinymapper.runner import TinyMapperRunner


@pytest.mark.parametrize(
    ("options", "aligner"),
    [
        ("--mapping 5spm --duplicates --filter --plot --no-cleanup", "bwa"),
        ("-m 5SPM", "bwa"),
        ("--mapping=5spm", "bwa"),
        ("--mapping iterative --duplicates", "bowtie2"),
        ("--mapping normal --aligner minimap2", "minimap2"),
        ("-a bwa", "bwa"),
        ("--aligner=BWA", "bwa"),
        ("--duplicates --filter", "bowtie2"),
        # The last one counts, as for click
        ("--mapping 5spm --mapping iterative", "bowtie2"),
    ],
)
def test_the_aligner_of_hicstuff_s_options(options, aligner):
    assert hicstuff_aligner(options) == aligner


@pytest.mark.parametrize(
    ("options", "mapping"),
    [
        ("--mapping 5spm --duplicates", "5spm"),
        ("-m Iterative", "iterative"),
        ("--mapping=cutsite", "cutsite"),
        ("--duplicates --filter", "normal"),
    ],
)
def test_the_mapping_mode_of_hicstuff_s_options(options, mapping):
    assert hicstuff_mapping(options) == mapping


@pytest.mark.parametrize(
    ("options", "balance", "option"),
    [
        ("--mapping 5spm", "", ""),
        ("--mapping 5spm", "  ", ""),
        ("--mapping 5spm", "--cis-only --min-nnz 3", "--balancing-args '--cis-only --min-nnz 3' "),
        ("--mapping 5spm", "--mad-max 7", "--balancing-args '--mad-max 7' "),
    ],
)
def test_the_balancing_arguments_of_balance(options, balance, option):
    """--balance goes to cooler balance through hicstuff's --balancing-args;
    empty, it adds nothing, and hicstuff balances with cooler's defaults."""
    assert hicstuff_balancing(options, balance) == option


@pytest.mark.parametrize(
    "options",
    [
        "--mapping 5spm -B '--mad-max 5'",
        "--mapping 5spm --balancing-args '--mad-max 5'",
        "--mapping 5spm --balancing-args='--mad-max 5'",
    ],
)
def test_hicstuff_s_balancing_arguments_win_over_balance(options, caplog):
    assert hicstuff_balancing(options, "--cis-only") == ""
    assert "--balance is not used" in caplog.text


@pytest.fixture
def hicstuff_on_path(tmp_path, monkeypatch):
    """Put a hicstuff that prints the given text as its version on the PATH."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()

    def install(text):
        script = bin_dir / "hicstuff"
        script.write_text(f"#!/bin/sh\necho '{text}'\n")
        script.chmod(0o755)

    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")
    return install


def test_the_version_of_hicstuff(hicstuff_on_path):
    hicstuff_on_path("hicstuff, version 4.1.0")
    assert hicstuff_version() == (4, 1, 0)
    hicstuff_on_path("hicstuff")
    assert hicstuff_version() is None


def test_no_hicstuff_has_no_version(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    assert hicstuff_version() is None


def test_an_old_hicstuff_cannot_map_in_mode_5spm(tmp_path, hicstuff_on_path):
    spec = JobSpec(mode="hic", sample="reads/JS001", genome="genome/W303", output=tmp_path)
    hicstuff_on_path("hicstuff, version 3.2.5")
    with pytest.raises(RuntimeError, match=r"hicstuff 3\.2\.5 cannot map with --mapping 5spm"):
        check_hicstuff(spec)
    # A dry run runs no hicstuff, and bowtie2 maps with any
    check_hicstuff(spec.model_copy(update={"dry_run": True}))
    check_hicstuff(spec.model_copy(update={"hicstuff_opts": "--mapping iterative"}))
    hicstuff_on_path("hicstuff, version 4.1.0")
    check_hicstuff(spec)
    hicstuff_on_path("a hicstuff that does not tell")
    check_hicstuff(spec)


@pytest.mark.parametrize("fasta", [True, False])
def test_the_genome_s_bwa_index(tmp_path, fasta):
    genome = tmp_path / "W303"
    prefix = Path(f"{genome}.fa") if fasta else genome
    assert bwa_index_prefix(str(genome)) is None
    for suffix in BWA_INDEX[:-1]:
        Path(f"{prefix}{suffix}").touch()
    assert bwa_index_prefix(str(genome)) is None
    Path(f"{prefix}{BWA_INDEX[-1]}").touch()
    assert bwa_index_prefix(str(genome)) == prefix


def test_glob_escape():
    assert glob_escape("JS001^AB*C?[D]") == "JS001^AB[*]C[?][[]D]"


@pytest.fixture
def hic(tmp_path):
    spec = JobSpec(
        mode="hic", sample="reads/JS[1]", genome="genome/W303", output=tmp_path, hash="TSTRUN"
    )
    return spec, TinyMapperRunner(spec).paths


def test_hicstuff_s_logs_of_the_run(hic):
    spec, _ = hic
    for name in ("JS[1]^TSTRUN.hicstuff_20261205101531", "JS[1]^TSTRUN.hicstuff_20261205101530"):
        (spec.output / f"{name}.log").touch()
    (spec.output / "JS[1]^OTHERS.hicstuff_20261205101532.log").touch()
    assert [path.name for path in _hicstuff_logs(spec)] == [
        "JS[1]^TSTRUN.hicstuff_20261205101530.log",
        "JS[1]^TSTRUN.hicstuff_20261205101531.log",
    ]


def test_hicstuff_s_temporary_directory_is_removed(hic):
    spec, paths = hic
    tmp = paths.hicstuff_tmp_dir
    assert tmp == spec.output / "tmp" / "JS[1]^TSTRUN"
    (tmp / "genome_index").mkdir(parents=True)
    (tmp / "JS[1]^TSTRUN.for.bam").touch()
    # --keepIntermediate keeps its files, but not the bwa index hicstuff built
    remove_hicstuff_tmp(spec.model_copy(update={"keep_intermediate": True}), paths)
    assert [path.name for path in tmp.iterdir()] == ["JS[1]^TSTRUN.for.bam"]
    remove_hicstuff_tmp(spec.model_copy(update={"dry_run": True}), paths)
    assert tmp.is_dir()
    remove_hicstuff_tmp(spec, paths)
    assert not tmp.exists()
    remove_hicstuff_tmp(spec, paths)
