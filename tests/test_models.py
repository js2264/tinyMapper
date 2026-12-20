"""Tests for JobSpec model validation and to_cli_args round-trip."""

from __future__ import annotations

import shlex

import pytest

from tinymapper._umi import UMI_REGEX
from tinymapper.models import (
    HICSTUFF_OPTS,
    JobSpec,
    TinyMapperMode,
    _generate_hash,
    cuts_at_no_site,
)

# ------------------------------------------------------------------ #
#  _generate_hash                                                      #
# ------------------------------------------------------------------ #


def test_generate_hash_format():
    h = _generate_hash()
    assert len(h) == 6
    assert h.isalnum()
    assert h == h.upper()


def test_generate_hash_is_random():
    hashes = {_generate_hash() for _ in range(50)}
    assert len(hashes) > 1


# ------------------------------------------------------------------ #
#  TinyMapperMode                                                      #
# ------------------------------------------------------------------ #


@pytest.mark.parametrize(
    "raw,expected",
    [
        ("chip", TinyMapperMode.chip),
        ("ChIP", TinyMapperMode.chip),
        ("CHIP", TinyMapperMode.chip),
        ("rna", TinyMapperMode.rna),
        ("RNA", TinyMapperMode.rna),
        ("atac", TinyMapperMode.atac),
        ("ATAC", TinyMapperMode.atac),
        ("mnase", TinyMapperMode.mnase),
        ("MNase", TinyMapperMode.mnase),
        ("hic", TinyMapperMode.hic),
        ("HiC", TinyMapperMode.hic),
        ("microc", TinyMapperMode.microc),
        ("MicroC", TinyMapperMode.microc),
        ("Micro-C", TinyMapperMode.microc),
        ("shotgun", TinyMapperMode.shotgun),
    ],
)
def test_mode_normalisation(raw, expected):
    spec = JobSpec(mode=raw, sample="/reads/JS001", genome="/genome/W303/W303")
    assert spec.mode == expected


# ------------------------------------------------------------------ #
#  JobSpec defaults                                                    #
# ------------------------------------------------------------------ #


def test_jobspec_defaults():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/genome/W303/W303")
    assert spec.threads == 8
    assert spec.alignment == ""
    assert spec.filter_opts == "-f 0x001 -f 0x002 -F 0x004 -F 0x008 -q 10"
    assert spec.gsize == "13000000"
    assert not spec.keep_duplicates
    assert not spec.keep_intermediate
    assert not spec.do_input
    assert not spec.do_calibration
    assert spec.do_peaks  # chip → peaks


def test_jobspec_hash_auto_populated():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/genome/W303/W303")
    assert len(spec.hash) == 6
    assert spec.hash.isalnum()


def test_jobspec_hash_preserved_when_set():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/genome/W303/W303", hash="ABC123")
    assert spec.hash == "ABC123"


# ------------------------------------------------------------------ #
#  Derived properties                                                  #
# ------------------------------------------------------------------ #


def test_sample_base():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/genome/W303/W303")
    assert spec.sample_base == "JS001"


def test_genome_base():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/genome/W303/W303")
    assert spec.genome_base == "W303"


def test_input_base_empty():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303")
    assert spec.input_base == ""


def test_input_base_set():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303", input="/reads/JS002")
    assert spec.input_base == "JS002"


def test_do_peaks_chip():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303")
    assert spec.do_peaks is True


def test_do_peaks_rna():
    spec = JobSpec(mode="rna", sample="/reads/JS001", genome="/g/W303/W303")
    assert spec.do_peaks is False


def test_do_peaks_atac():
    spec = JobSpec(mode="atac", sample="/reads/JS001", genome="/g/W303/W303")
    assert spec.do_peaks is True


def test_do_peaks_mnase():
    spec = JobSpec(mode="mnase", sample="/reads/JS001", genome="/g/W303/W303")
    assert spec.do_peaks is False


def test_do_peaks_hic():
    spec = JobSpec(mode="hic", sample="/reads/JS001", genome="/g/W303/W303")
    assert spec.do_peaks is False


def test_remove_duplicates_flag_default():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303")
    assert spec.remove_duplicates_flag == "-r"


def test_remove_duplicates_flag_keep():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303", keep_duplicates=True)
    assert spec.remove_duplicates_flag == ""


def test_exclude_duplicates_flag_default():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303")
    assert spec.exclude_duplicates_flag == "--samFlagExclude 1024"


def test_exclude_duplicates_flag_keep():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303", keep_duplicates=True)
    assert spec.exclude_duplicates_flag == ""


def test_markdup_umi_option():
    """With --umi, samtools markdup reads the UMI at the end of the read
    names: one shell word, the regex, after --barcode-rgx."""
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303")
    assert spec.markdup_umi_option == ""
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303", umi=True)
    assert shlex.split(spec.markdup_umi_option) == ["--barcode-rgx", UMI_REGEX]
    assert spec.markdup_umi_option.endswith(" ")
    # It removes duplicates, as without --umi
    assert spec.remove_duplicates_flag == "-r"
    assert spec.exclude_duplicates_flag == "--samFlagExclude 1024"


def test_umi_is_refused_with_duplicates():
    with pytest.raises(ValueError, match="--umi removes the duplicates by UMI, and --duplicates"):
        JobSpec(
            mode="chip",
            sample="/reads/JS001",
            genome="/g/W303/W303",
            umi=True,
            keep_duplicates=True,
        )


def test_blacklist_options_empty():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303")
    assert spec.blacklist_options == ""


def test_blacklist_options_set():
    spec = JobSpec(
        mode="chip",
        sample="/reads/JS001",
        genome="/g/W303/W303",
        blacklist="/path/to/blacklist.bed",
    )
    assert spec.blacklist_options == "--blackListFileName /path/to/blacklist.bed"


def test_mnase_sizes_parsing():
    spec = JobSpec(
        mode="mnase", sample="/reads/JS001", genome="/g/W303/W303", mnase_sizes="150,200"
    )
    assert spec.mnase_min_size == "150"
    assert spec.mnase_max_size == "200"


def test_hic_base_rez_single():
    spec = JobSpec(mode="hic", sample="/reads/JS001", genome="/g/W303/W303", binning="1000")
    assert spec.hic_base_rez == "1000"


def test_hic_base_rez_multi():
    spec = JobSpec(
        mode="hic", sample="/reads/JS001", genome="/g/W303/W303", binning="1000,2000,4000"
    )
    assert spec.hic_base_rez == "1000"


@pytest.mark.parametrize(("mode", "hic"), [("hic", True), ("microc", True), ("mnase", False)])
def test_hicstuff_maps_hic_and_microc(mode, hic):
    assert JobSpec(mode=mode, sample="/reads/JS001", genome="/g/W303/W303").is_hic is hic


@pytest.mark.parametrize(
    ("restriction", "no_site"),
    [
        ("mnase", True),
        ("MNase", True),
        (" dnase ", True),
        ("100", True),
        ("DpnII", False),
        ("HpaII,HinfI", False),
        ("DpnII,100", False),
    ],
)
def test_restrictions_that_cut_at_no_site(restriction, no_site):
    assert cuts_at_no_site(restriction) is no_site


# ------------------------------------------------------------------ #
#  Validation                                                          #
# ------------------------------------------------------------------ #


def test_microc_digests_with_mnase():
    """-m MicroC's restriction is mnase: the default becomes it, mnase in
    any case is kept, any other is refused."""
    spec = JobSpec(mode="microc", sample="/reads/JS001", genome="/g/W303/W303")
    assert spec.restriction == "mnase"
    # --hicstuff's default, without --filter, which hicstuff refuses with mnase
    assert spec.hicstuff_opts == "--mapping 5spm --duplicates --plot --no-cleanup"
    given = JobSpec(mode="microc", sample="/r/JS001", genome="/g/W303", restriction="MNase")
    assert given.restriction == "MNase"
    with pytest.raises(ValueError, match="-m MicroC maps a library digested with MNase"):
        JobSpec(mode="microc", sample="/reads/JS001", genome="/g/W303", restriction="DpnII")
    # A blank --restriction is none, which becomes mnase too
    blank = JobSpec(mode="microc", sample="/r/JS001", genome="/g/W303", restriction="  ")
    assert blank.restriction == "mnase"
    # --hicstuff's own --enzyme, which hicstuff would take over mnase, is
    # refused but for mnase
    with pytest.raises(ValueError, match="not with --hicstuff's --enzyme DpnII: leave it out"):
        JobSpec(
            mode="microc", sample="/r/JS001", genome="/g/W303", hicstuff_opts="-m 5spm -e DpnII"
        )
    with pytest.raises(ValueError, match="not with --hicstuff's --enzyme 1000"):
        JobSpec(mode="microc", sample="/r/JS001", genome="/g/W303", hicstuff_opts="--enzyme=1000")
    own = JobSpec(
        mode="microc", sample="/r/JS001", genome="/g/W303", hicstuff_opts="-m 5spm --enzyme MNase"
    )
    assert own.restriction == "mnase"


def test_hic_has_no_restriction_by_default():
    """A Hi-C run gives hicstuff no enzyme by default, which it infers from the
    reads; a restriction given is kept, mnase included, without its blanks."""
    assert JobSpec(mode="hic", sample="/r/JS001", genome="/g/W303").restriction == ""
    blank = JobSpec(mode="hic", sample="/r/JS001", genome="/g/W303", restriction=" ")
    assert blank.restriction == ""
    given = JobSpec(mode="hic", sample="/r/JS001", genome="/g/W303", restriction=" DpnII ")
    assert given.restriction == "DpnII"
    assert JobSpec(mode="hic", sample="/r/JS001", genome="/g/W303", restriction="MNase")
    # Another enzyme in --hicstuff is for the user to give
    hic = JobSpec(mode="hic", sample="/r/JS001", genome="/g/W303", hicstuff_opts="-e DpnII")
    assert hic.hicstuff_opts == "-e DpnII"


def test_calibration_without_input_raises():
    with pytest.raises(ValueError, match="--calibration requires --input"):
        JobSpec(
            mode="chip",
            sample="/reads/JS001",
            genome="/g/W303/W303",
            calibration="/g/CBS138/CBS138",
        )


def test_calibration_with_input_ok():
    spec = JobSpec(
        mode="chip",
        sample="/reads/JS001",
        genome="/g/W303/W303",
        input="/reads/JS002",
        calibration="/g/CBS138/CBS138",
    )
    assert spec.do_calibration


@pytest.mark.parametrize(
    ("kwargs", "options"),
    [
        ({"mode": "hic"}, HICSTUFF_OPTS),
        (
            {"mode": "hic", "restriction": "DNase"},
            "--mapping 5spm --duplicates --plot --no-cleanup",
        ),
        ({"mode": "hic", "restriction": "1000"}, "--mapping 5spm --duplicates --plot --no-cleanup"),
        ({"mode": "microc", "hicstuff_opts": "-m 5spm -D"}, "-m 5spm -D"),
        ({"mode": "mnase", "restriction": "mnase"}, HICSTUFF_OPTS),
    ],
)
def test_hicstuff_s_default_without_sites(kwargs, options):
    """The default --hicstuff of a Hi-C run whose restriction cuts at no site
    leaves out --filter; options given are kept."""
    spec = JobSpec(sample="/reads/JS001", genome="/g/W303/W303", **kwargs)
    assert spec.hicstuff_opts == options


# ------------------------------------------------------------------ #
#  to_cli_args round-trip                                              #
# ------------------------------------------------------------------ #


def test_to_cli_args_of_microc():
    spec = JobSpec(mode="microc", sample="/reads/JS001", genome="/g/W303/W303", hash="TSTRUN")
    args = spec.to_cli_args()
    assert args[args.index("--mode") + 1] == "MicroC"
    assert args[args.index("--restriction") + 1] == "mnase"
    assert args[args.index("--hicstuff") + 1] == "--mapping 5spm --duplicates --plot --no-cleanup"
    assert JobSpec(**{"mode": "MicroC", "sample": "/reads/JS001", "genome": "/g/W303/W303"})


def test_to_cli_args_minimal():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303", hash="TSTRUN")
    args = spec.to_cli_args()
    assert "--mode" in args
    assert "ChIP" in args
    assert "--sample" in args
    assert "/reads/JS001" in args
    assert "--genome" in args
    assert "/g/W303/W303" in args
    # Default flags should NOT be in args
    assert "--duplicates" not in args
    assert "--keepIntermediate" not in args
    assert "--blacklist" not in args


def test_to_cli_args_with_input():
    spec = JobSpec(
        mode="chip",
        sample="/reads/JS001",
        genome="/g/W303/W303",
        input="/reads/JS002",
        hash="TSTRUN",
    )
    args = spec.to_cli_args()
    assert "--input" in args
    assert "/reads/JS002" in args


def test_to_cli_args_with_flags():
    spec = JobSpec(
        mode="chip",
        sample="/reads/JS001",
        genome="/g/W303/W303",
        keep_duplicates=True,
        keep_intermediate=True,
        hash="TSTRUN",
    )
    args = spec.to_cli_args()
    assert "--duplicates" in args
    assert "--keepIntermediate" in args
    assert "--umi" not in args
    umi = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303", umi=True)
    assert "--umi" in umi.to_cli_args()


def test_to_cli_args_hic_includes_hic_opts():
    spec = JobSpec(
        mode="hic",
        sample="/reads/JS001",
        genome="/g/W303/W303",
        binning="1000",
        hash="TSTRUN",
    )
    args = spec.to_cli_args()
    # No --restriction: hicstuff infers the enzymes
    assert "--restriction" not in args
    assert "--binning" in args
    assert "1000" in args
    assert "--hicstuff" in args
    given = spec.model_copy(update={"restriction": "DpnII,HinfI"}).to_cli_args()
    assert given[given.index("--restriction") + 1] == "DpnII,HinfI"


def test_to_cli_args_mnase_includes_sizes():
    spec = JobSpec(
        mode="mnase",
        sample="/reads/JS001",
        genome="/g/W303/W303",
        mnase_sizes="150,200",
        hash="TSTRUN",
    )
    args = spec.to_cli_args()
    assert "--MNaseSizes" in args
    assert "150,200" in args


def test_to_cli_args_non_default_filter():
    spec = JobSpec(
        mode="chip",
        sample="/reads/JS001",
        genome="/g/W303/W303",
        filter_opts="-F 4 -q 5",
        hash="TSTRUN",
    )
    args = spec.to_cli_args()
    assert "--filter" in args
    idx = args.index("--filter")
    assert args[idx + 1] == "-F 4 -q 5"


def test_to_cli_args_non_default_alignment():
    spec = JobSpec(
        mode="chip",
        sample="/reads/JS001",
        genome="/g/W303/W303",
        alignment="--very-sensitive",
        hash="TSTRUN",
    )
    args = spec.to_cli_args()
    assert "--alignment" in args


def test_to_cli_args_default_alignment_omitted():
    """Default alignment option should be omitted from CLI args."""
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303", hash="TSTRUN")
    args = spec.to_cli_args()
    assert "--alignment" not in args


def test_to_cli_args_extend_reads_len():
    spec = JobSpec(
        mode="shotgun",
        sample="/reads/JS001",
        genome="/g/W303/W303",
        extend_reads_len=200,
        hash="TSTRUN",
    )
    args = spec.to_cli_args()
    assert "--extend-reads" in args
    assert "200" in args


def test_to_cli_args_extend_reads_len_omitted_when_none():
    spec = JobSpec(mode="chip", sample="/reads/JS001", genome="/g/W303/W303", hash="TSTRUN")
    args = spec.to_cli_args()
    assert "--extend-reads" not in args


def test_to_cli_args_as_single_end():
    spec = JobSpec(
        mode="shotgun",
        sample="/reads/JS001",
        genome="/g/W303/W303",
        as_single_end=True,
        hash="TSTRUN",
    )
    args = spec.to_cli_args()
    assert "--as-single-end" in args


def test_to_cli_args_as_single_end_omitted_by_default():
    spec = JobSpec(mode="shotgun", sample="/reads/JS001", genome="/g/W303/W303", hash="TSTRUN")
    args = spec.to_cli_args()
    assert "--as-single-end" not in args
