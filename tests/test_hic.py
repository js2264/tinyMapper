"""The Hi-C mode's helpers (tinymapper.modes.hic): the aligner hicstuff runs,
the genome's bwa index, and hicstuff's temporary directory."""

from __future__ import annotations

import os
import shlex
import subprocess
from pathlib import Path

import pytest

from tinymapper.models import HICSTUFF_OPTS, HICSTUFF_OPTS_NO_SITES, JobSpec
from tinymapper.modes.hic import (
    BWA_INDEX,
    _hicstuff_logs,
    _move_outputs,
    _run_hicstuff,
    bwa_index_prefix,
    check_hicstuff,
    glob_escape,
    hicstuff_aligner,
    hicstuff_aligner_program,
    hicstuff_balancing,
    hicstuff_enzyme,
    hicstuff_mapping,
    hicstuff_nucleosomes,
    hicstuff_options,
    hicstuff_pairs,
    hicstuff_umi,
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
    ("options", "backend", "program"),
    [
        # In mapping mode 5spm, auto prefers pybwa, in-process
        (HICSTUFF_OPTS, None, None),
        ("--mapping 5spm --aligner-backend binary", None, "bwa"),
        ("-m 5spm --aligner-backend=BINARY", None, "bwa"),
        ("-m 5spm", "binary", "bwa"),
        # The options win over $HICSTUFF_ALIGNER_BACKEND, as for hicstuff
        ("-m 5spm --aligner-backend python", "binary", None),
        # Outside 5spm, auto runs the bwa program, when it is on the PATH
        ("--mapping normal --aligner bwa", None, "bwa"),
        ("--mapping normal -a bwa --aligner-backend python", None, None),
        ("--mapping iterative", None, "bowtie2"),
        ("--mapping normal --aligner minimap2", "python", "minimap2"),
    ],
)
def test_the_aligner_hicstuff_runs_from_the_path(options, backend, program, monkeypatch):
    if backend is None:
        monkeypatch.delenv("HICSTUFF_ALIGNER_BACKEND", raising=False)
    else:
        monkeypatch.setenv("HICSTUFF_ALIGNER_BACKEND", backend)
    assert hicstuff_aligner_program(options) == program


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
    that has the command nucleosomes, or not, and whose pipeline has --umi, or
    not."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()

    def install(text, nucleosomes=True, umi=False):
        script = bin_dir / "hicstuff"
        missing = "" if nucleosomes else 'if [ "$1" = nucleosomes ]; then exit 2; fi\n'
        if umi:
            missing += (
                'if [ "$1" = pipeline ]; then echo "  -D, --duplicates  Filter PCR duplicates."; '
                'echo "  --umi  Filter PCR duplicates by UMI (sets -D)."; exit 0; fi\n'
            )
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
    spec = JobSpec(
        mode="hic",
        sample="reads/JS001",
        genome="genome/W303",
        output=tmp_path,
        restriction="DpnII,HinfI",
    )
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


def test_an_old_hicstuff_cannot_infer_the_enzymes(tmp_path, hicstuff_on_path):
    """Without --restriction, hicstuff is given no enzyme, and infers them from
    the reads, which hicstuff 4.2.0 added: an older one would cut the genome
    into chunks of 5000 bp instead."""
    spec = JobSpec(mode="hic", sample="reads/JS001", genome="genome/W303", output=tmp_path)
    hicstuff_on_path("hicstuff, version 4.1.0")
    with pytest.raises(
        RuntimeError,
        match=r"hicstuff 4\.1\.0 cannot infer the restriction enzymes from the reads, .* it "
        r"needs hicstuff 4\.2\.0 or newer\. Upgrade hicstuff, or give the library's enzymes "
        r"with --restriction",
    ):
        check_hicstuff(spec)
    # Whatever maps: bowtie2 as well
    with pytest.raises(RuntimeError, match="cannot infer the restriction enzymes"):
        check_hicstuff(spec.model_copy(update={"hicstuff_opts": "--mapping iterative"}))
    # Enzymes given, by --restriction or by --hicstuff's own --enzyme, and a
    # dry run, which runs no hicstuff, are not checked
    check_hicstuff(spec.model_copy(update={"restriction": "DpnII,HinfI"}))
    check_hicstuff(spec.model_copy(update={"hicstuff_opts": "--mapping 5spm -e DpnII"}))
    check_hicstuff(spec.model_copy(update={"dry_run": True}))
    # Older still, it says what upgrading to 4.2.0 fixes: both
    hicstuff_on_path("hicstuff, version 3.2.5")
    with pytest.raises(RuntimeError, match=r"hicstuff 3\.2\.5 cannot infer"):
        check_hicstuff(spec)
    for version in ("4.2.0", "4.3.0"):
        hicstuff_on_path(f"hicstuff, version {version}")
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
        # --umi sets --duplicates
        ("--mapping 5spm --umi", "valid_idx_pcrfree"),
        ("--mapping 5spm --filter --umi", "valid_idx_pcrfree"),
    ],
)
def test_the_final_pairs_of_hicstuff_s_options(options, pairs):
    assert hicstuff_pairs(options) == pairs


def test_umi_is_given_to_hicstuff_once():
    """--umi adds --umi to hicstuff's options, unless --hicstuff gives it;
    a Micro-C run keeps its default without --filter."""
    assert "--umi" not in shlex.split(hicstuff_options(_spec()))
    assert hicstuff_options(_spec(umi=True)) == f"{HICSTUFF_OPTS} --umi"
    given = "--mapping 5spm --umi --plot --no-cleanup"
    assert hicstuff_options(_spec(umi=True, hicstuff_opts=given)) == given
    assert hicstuff_options(_spec("microc", umi=True)) == f"{HICSTUFF_OPTS_NO_SITES} --umi"


def test_a_hicstuff_without_umi_cannot_remove_duplicates_by_umi(hicstuff_on_path):
    """hicstuff 4.3.0 and older have no --umi; a hicstuff of its default
    branch that has it, whatever its version, removes the duplicates by UMI."""
    spec = _spec(umi=True, restriction="DpnII")
    hicstuff_on_path("hicstuff, version 4.3.0")
    assert hicstuff_umi() is False
    with pytest.raises(
        RuntimeError,
        match=r"hicstuff 4\.3\.0 cannot remove the PCR duplicates of a Hi-C run by UMI: its "
        r"pipeline has no --umi, which hicstuff 4\.4\.0 added",
    ):
        check_hicstuff(spec)
    # Neither a dry run nor a run without --umi is refused
    check_hicstuff(spec.model_copy(update={"dry_run": True}))
    check_hicstuff(_spec(restriction="DpnII"))
    hicstuff_on_path("hicstuff, version 4.3.0", umi=True)
    assert hicstuff_umi() is True
    check_hicstuff(spec)


def test_hicstuff_s_help_in_colour_has_its_umi(tmp_path, monkeypatch):
    """rich-click colours hicstuff's help when FORCE_COLOR is set: its --umi
    is found all the same."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    script = bin_dir / "hicstuff"
    script.write_text(
        "#!/bin/sh\nprintf '\\033[1;36m--umi\\033[0m  \\033[1mFilter\\033[0m PCR duplicates by UMI\\n'\n"
    )
    script.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")
    assert "\x1b[1;36m--umi" in subprocess.run(["hicstuff"], capture_output=True, text=True).stdout
    assert hicstuff_umi() is True


def test_no_hicstuff_tells_no_umi(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    assert hicstuff_umi() is None


def test_a_hicstuff_whose_pipeline_fails_tells_no_umi(monkeypatch):
    def failing(command, **kwargs):
        return subprocess.CompletedProcess(command, 1, stdout="", stderr="Traceback")

    monkeypatch.setattr(subprocess, "run", failing)
    assert hicstuff_umi() is None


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


@pytest.mark.parametrize(
    ("kwargs", "enzyme"),
    [
        # None: hicstuff infers them from the reads
        (dict(), None),
        (dict(restriction=" "), None),
        (dict(restriction="DpnII,HinfI"), "DpnII,HinfI"),
        (dict(hicstuff_opts="--mapping 5spm --enzyme DpnII"), "DpnII"),
        (dict(hicstuff_opts="-m 5spm --enzyme=HinfI"), "HinfI"),
        # --hicstuff's own comes after --restriction's on hicstuff's command
        # line, and wins, as for click
        (dict(restriction="HinfI", hicstuff_opts="-m 5spm -e DpnII"), "DpnII"),
        (dict(mode="microc"), "mnase"),
    ],
)
def test_the_enzymes_hicstuff_is_given(kwargs, enzyme):
    assert hicstuff_enzyme(_spec(**kwargs)) == enzyme


@pytest.mark.parametrize(
    ("restriction", "hicstuff_says", "raised"),
    [
        (
            "",
            "ERROR :: Filtering 3C events (-f) needs a restriction enzyme: none stands out in "
            "the reads. Give it with -e.",
            RuntimeError,
        ),
        ("", "ERROR :: another failure", subprocess.CalledProcessError),
        # Given its enzymes, hicstuff infers none
        ("DpnII", "none stands out in the reads", subprocess.CalledProcessError),
    ],
)
def test_hicstuff_that_finds_no_enzyme_in_the_reads(
    tmp_path, monkeypatch, restriction, hicstuff_says, raised
):
    """hicstuff stops a run that filters its pairs when no enzyme stands out in
    the reads, and asks for -e: the run says to give --restriction."""
    spec = JobSpec(
        mode="hic",
        sample="reads/JS001",
        genome="genome/W303",
        output=tmp_path,
        hash="TSTRUN",
        restriction=restriction,
    )
    paths = TinyMapperRunner(spec).paths
    (tmp_path / "JS001^TSTRUN.hicstuff_20261215120000.log").write_text(
        f"## hicstuff: v4.3.0 log file\n---\n{hicstuff_says}\n"
    )

    def fail(cmd, *args, **kwargs):
        raise subprocess.CalledProcessError(1, cmd)

    monkeypatch.setattr("tinymapper.modes.hic.run_cmd", fail)
    with pytest.raises(raised) as caught:
        _run_hicstuff(spec, paths, Path("JS001_R1.fq.gz"), Path("JS001_R2.fq.gz"), tmp_path / "log")
    if raised is RuntimeError:
        assert "found no restriction enzyme in the reads" in str(caught.value)
        assert "give the enzymes with --restriction" in str(caught.value)


def test_filtering_with_hicstuff_s_own_enzyme_without_sites_is_refused():
    """--hicstuff's own --enzyme counts, as hicstuff takes it over --restriction."""
    spec = _spec(hicstuff_opts="--mapping 5spm --enzyme DNase --filter")
    with pytest.raises(RuntimeError, match="which hicstuff refuses with --enzyme DNase"):
        check_hicstuff(spec)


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
