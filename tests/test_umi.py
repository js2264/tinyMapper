"""UMIs in read names, for --umi (tinymapper._umi)."""

from __future__ import annotations

import gzip
import re
import shlex

import pytest

from tinymapper._umi import UMI_FORMATS, UMI_REGEX, check_umis, first_read_name, read_umi


@pytest.mark.parametrize(
    ("name", "umi"),
    [
        # umi_tools extract, autobcl2fastq
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTACGTA", "ACGTACGTA"),
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTNNNNN", "ACGTNNNNN"),
        ("SRR1234.5_CCGGTTAA_ACGTACGT", "ACGTACGT"),
        # BCL Convert: the 8th field, two UMIs joined by + for dual UMIs
        ("A00123:8:HV2KTDSXY:1:1101:1000:2000:ACGTAC", "ACGTAC"),
        ("A00123:8:HV2KTDSXY:1:1101:1000:2000:ACGTAC+TTGANN", "ACGTAC+TTGANN"),
        # fastp, with a prefix
        ("NB551106:9:H5Y5GBGX2:1:22306:18028:6489:UMI_GAGTCCGA", "GAGTCCGA"),
        # the pairs that hicstuff's mapping mode cutsite makes from a read pair,
        # and the mate suffix bowtie2 keeps in the names of single reads
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTACGTA:01", "ACGTACGTA"),
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTACGTA/1", "ACGTACGTA"),
        # no UMI
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000", None),
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000:01", None),
        ("SRR1234.5", None),
        ("read_acgt", None),
        ("read_", None),
        ("read_ACGT+", None),
        # bases after a colon that is not the 8th field's: the index that ends
        # a FASTQ comment joined to the name, or a name of another form
        ("A00123:8:HV2KTDSXY:1:1101:1000:2000_1:N:0:ACGTACGT", None),
        ("A00123:8:HV2KTDSXY:1:1101:1000:2000_1:N:0:ACGTACGT+TTGATTGA", None),
        ("SRR1234.5:ACGTACGT", None),
        ("x:N", None),
    ],
)
def test_read_umi(name, umi):
    assert read_umi(name) == umi
    # samtools markdup reads the same UMI in the names that carry one
    if umi is not None:
        assert re.search(UMI_REGEX, name)[1] == umi


def test_the_regex_is_a_posix_extended_one_whose_first_group_is_the_umi():
    """samtools markdup --barcode-rgx reads a POSIX extended regular
    expression, and takes its first group for the barcode: no (?:...), no \\d,
    no lookaround, which POSIX does not have."""
    assert "(?" not in UMI_REGEX and "\\d" not in UMI_REGEX
    assert UMI_REGEX.index("(") == UMI_REGEX.index("([ACGTN]")
    # A shell word of its own, as the commands give it to samtools
    assert shlex.split(shlex.quote(UMI_REGEX)) == [UMI_REGEX]
    assert re.compile(UMI_REGEX).groups == 4


def _fastq(path, name, compressed=True):
    record = f"@{name} 1:N:0:ACGTACGT+TTGATTGA\nACGTACGTAC\n+\nIIIIIIIIII\n"
    if compressed:
        with gzip.open(path, "wt") as handle:
            handle.write(record)
    else:
        path.write_text(record)
    return path


@pytest.mark.parametrize("compressed", [True, False])
def test_first_read_name(tmp_path, compressed):
    """The name up to the first space, without the @ and a /1 or /2."""
    reads = _fastq(tmp_path / "R1.fq.gz", "r1_ACGT/1", compressed)
    assert first_read_name(reads) == "r1_ACGT"
    empty = tmp_path / "empty.fq"
    empty.write_text("")
    assert first_read_name(empty) is None
    bare = tmp_path / "bare.fq"
    bare.write_text("@\nACGT\n+\nIIII\n")
    assert first_read_name(bare) is None


def test_check_umis(tmp_path):
    """The first read of each FASTQ file must carry a UMI: the error names the
    file, its read and the UMIs read. Missing mates and empty files are left
    out."""
    with_umi = _fastq(tmp_path / "umi_R1.fq.gz", "VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTA")
    bcl = _fastq(tmp_path / "bcl_R1.fq.gz", "A00123:8:HV2KTDSXY:1:1101:1000:2000:ACGT+TTGA")
    empty = tmp_path / "empty_R1.fq.gz"
    empty.write_text("")
    check_umis([with_umi, bcl, None, empty])
    without = _fastq(tmp_path / "plain_R2.fq.gz", "VH01234:12:AAAKWNFM5:1:1101:1000:2000")
    with pytest.raises(RuntimeError, match="carry none") as error:
        check_umis([with_umi, without])
    message = str(error.value)
    assert str(without) in message
    assert "first read is named VH01234:12:AAAKWNFM5:1:1101:1000:2000." in message
    assert UMI_FORMATS in message


def test_check_umis_of_names_an_aligner_cuts(tmp_path):
    """STAR cuts read names at their first /: a UMI after it would be lost."""
    after = _fastq(tmp_path / "after_R1.fq.gz", "VH01234:12:AAAKWNFM5:1:1101:1000:2000/1_ACGTA")
    before = _fastq(tmp_path / "before_R1.fq.gz", "VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTA/1")
    check_umis([after, before])
    check_umis([before], cut_at="/", aligner="STAR")
    with pytest.raises(RuntimeError, match="STAR cuts read names at their first /") as error:
        check_umis([before, after], cut_at="/", aligner="STAR")
    assert str(after) in str(error.value)
