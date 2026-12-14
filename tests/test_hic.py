"""The Hi-C mode's helpers (tinymapper.modes.hic): the aligner hicstuff runs,
the genome's bwa index, and hicstuff's temporary directory."""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from tinymapper.models import HICSTUFF_OPTS, JobSpec
from tinymapper.modes.hic import (
    BWA_INDEX,
    _hicstuff_logs,
    _move_outputs,
    bwa_index_prefix,
    check_hicstuff,
    glob_escape,
    hicstuff_aligner,
    hicstuff_balancing,
    hicstuff_mapping,
    hicstuff_nucleosomes,
    hicstuff_options,
    hicstuff_pairs,
    hicstuff_version,
    remove_hicstuff_tmp,
    require_nucleosomes,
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
    """Put a hicstuff that prints the given text as its version on the PATH,
    and that has the command nucleosomes, or not."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()

    def install(text, nucleosomes=True):
        script = bin_dir / "hicstuff"
        missing = "" if nucleosomes else 'if [ "$1" = nucleosomes ]; then exit 2; fi\n'
        script.write_text(f"#!/bin/sh\n{missing}echo '{text}'\n")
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


# ------------------------------------------------------------------ #
#  Micro-C: a Hi-C library digested with MNase                         #
# ------------------------------------------------------------------ #


@pytest.mark.parametrize(
    ("options", "pairs"),
    [
        (HICSTUFF_OPTS, "valid_idx_pcrfree"),
        ("-m 5spm -D -p", "valid_idx_pcrfree"),
        ("--mapping 5spm --filter", "valid_idx_filtered"),
        ("-m 5spm -f -p", "valid_idx_filtered"),
        # hicstuff's -d is --distance-law, not --duplicates
        ("-m 5spm -d", "valid_idx"),
        ("--mapping 5spm --plot --no-cleanup", "valid_idx"),
    ],
)
def test_the_final_pairs_of_hicstuff_s_options(options, pairs):
    assert hicstuff_pairs(options) == pairs


def _spec(mode="hic", **kwargs):
    return JobSpec(mode=mode, sample="reads/JS001", genome="genome/W303", **kwargs)


@pytest.mark.parametrize(
    ("kwargs", "options"),
    [
        (dict(), HICSTUFF_OPTS),
        (dict(restriction="DpnII,HinfI"), HICSTUFF_OPTS),
        (dict(restriction="mnase"), "--mapping 5spm --duplicates --plot --no-cleanup"),
        (dict(restriction="100"), "--mapping 5spm --duplicates --plot --no-cleanup"),
        (dict(mode="microc"), "--mapping 5spm --duplicates --plot --no-cleanup"),
        # The user's options are kept as given
        (dict(mode="microc", hicstuff_opts="-m 5spm -D"), "-m 5spm -D"),
    ],
)
def test_hicstuff_s_options_without_filter_for_a_restriction_without_sites(kwargs, options):
    assert hicstuff_options(_spec(**kwargs)) == options


def test_hicstuff_s_options_of_a_spec_changed_after_it_was_made():
    """JobSpec drops --filter from the default as it is made; a copy given
    another restriction has it dropped all the same."""
    spec = _spec().model_copy(update={"restriction": "mnase"})
    assert spec.hicstuff_opts == HICSTUFF_OPTS
    assert hicstuff_options(spec) == "--mapping 5spm --duplicates --plot --no-cleanup"


@pytest.mark.parametrize("options", ["--mapping 5spm --filter", "-m 5spm -f -D"])
@pytest.mark.parametrize("mode, restriction", [("microc", "mnase"), ("hic", "DNase")])
def test_filtering_with_a_restriction_without_sites_is_refused(options, mode, restriction):
    spec = _spec(mode, restriction=restriction, hicstuff_opts=options)
    with pytest.raises(RuntimeError, match="needs restriction enzymes: MNase, DNase and chunk"):
        check_hicstuff(spec)
    # A dry run too: its commands would fail
    with pytest.raises(RuntimeError, match="Leave out --filter"):
        check_hicstuff(spec.model_copy(update={"dry_run": True}))


@pytest.mark.parametrize("mode", ["microc", "hic"])
def test_micro_c_needs_hicstuff_nucleosomes(mode, hicstuff_on_path):
    """hicstuff 4.2.0 and older, which have no command nucleosomes, neither
    shift a Micro-C map by default nor write its nucleosomes; a hicstuff of
    its default branch that has it, whatever its version, does."""
    spec = _spec(mode, restriction="mnase")
    hicstuff_on_path("hicstuff, version 4.2.0", nucleosomes=False)
    assert hicstuff_nucleosomes() is False
    with pytest.raises(
        RuntimeError,
        match=r"hicstuff 4\.2\.0 cannot map a Micro-C library .*no command nucleosomes, which "
        r"hicstuff 4\.3\.0 added",
    ):
        check_hicstuff(spec)
    # A Hi-C library maps with it
    check_hicstuff(_spec())
    hicstuff_on_path("hicstuff, version 4.2.0")
    assert hicstuff_nucleosomes() is True
    check_hicstuff(spec)


def test_no_hicstuff_tells_no_nucleosomes(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    assert hicstuff_nucleosomes() is None


def test_require_nucleosomes(tmp_path, monkeypatch, hicstuff_on_path):
    spec = _spec("mnase")
    hicstuff_on_path("hicstuff", nucleosomes=False)
    with pytest.raises(RuntimeError, match="hicstuff on the PATH cannot call: it has no command"):
        require_nucleosomes(spec, "call")
    hicstuff_on_path("hicstuff, version 4.3.1")
    require_nucleosomes(spec, "call")
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(RuntimeError, match="hicstuff not found in PATH, which is needed to call"):
        require_nucleosomes(spec, "call")
    require_nucleosomes(spec.model_copy(update={"dry_run": True}), "call")


@pytest.mark.parametrize("mode", ["microc", "hic"])
def test_the_nucleosomes_of_a_micro_c_run_go_to_its_tracks(mode, tmp_path):
    """hicstuff's nucleosome files, named after the run's prefix, go to
    tracks/<sample>/, named as tinymapper names its CPM tracks; the pairs
    after --duplicates (-D) as well."""
    options = "-m 5spm -D -p" if mode == "hic" else HICSTUFF_OPTS
    spec = JobSpec(
        mode=mode,
        sample="reads/JS001",
        genome="genome/W303",
        output=tmp_path,
        hash="TSTRUN",
        restriction="mnase",
        hicstuff_opts=options,
    )
    paths = TinyMapperRunner(spec).paths
    names = ("nucleosomes.bed", "nucleosome_positions.bw", "nucleosome_coverage.bw")
    for name in (*names, "valid_idx_pcrfree.pairs.gz"):
        (tmp_path / f"JS001^TSTRUN.{name}").write_text(name)
    _move_outputs(spec, paths, tmp_path / "log")
    tracks = tmp_path / "tracks" / "JS001"
    assert sorted(path.name for path in tracks.iterdir()) == [
        "JS001^mapped_W303^TSTRUN.nucleosome_coverage.CPM.bw",
        "JS001^mapped_W303^TSTRUN.nucleosome_positions.CPM.bw",
        "JS001^mapped_W303^TSTRUN.nucleosomes.bed",
    ]
    assert paths.sample_nucleosome_calls.read_text() == "nucleosomes.bed"
    assert Path(f"{paths.sample_pairs_valid_idx_pcrfree}.gz").is_file()
    assert not list(tmp_path.glob("JS001^TSTRUN.*"))


@pytest.mark.parametrize("extension", [".mcool", ".cool"])
def test_the_orientation_maps_go_beside_the_contact_map(extension, tmp_path):
    """hicstuff's orientation maps, beside the contact map, go to
    matrices/<sample>/ with it, named as tinymapper names its maps."""
    spec = JobSpec(
        mode="hic", sample="reads/JS001", genome="genome/W303", output=tmp_path, hash="TSTRUN"
    )
    paths = TinyMapperRunner(spec).paths
    for name in ("", ".same_strand", ".inward", ".outward"):
        (tmp_path / f"JS001^TSTRUN{name}{extension}").write_text(name)
    _move_outputs(spec, paths, tmp_path / "log")
    matrices = tmp_path / "matrices" / "JS001"
    assert sorted(path.name for path in matrices.iterdir()) == sorted(
        f"JS001^mapped_W303^TSTRUN{name}{extension}"
        for name in ("", ".inward", ".outward", ".same_strand")
    )
    assert paths.sample_orientation_map("inward", extension).read_text() == ".inward"
