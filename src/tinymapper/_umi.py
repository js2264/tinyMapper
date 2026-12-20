"""UMIs in read names, for --umi.

A run with --umi removes the duplicates by UMI: reads at the same coordinates
(and, for a pair, with its mate at the same coordinates) are duplicates only if
their names end with the same UMI. ``samtools markdup --barcode-rgx`` reads it
with :data:`UMI_REGEX`; hicstuff pipeline --umi reads the same names, for a
Hi-C run. The run checks, before it maps anything, that the first read of each
of its FASTQ files carries one (:func:`check_umis`).
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path

#: The UMI that ends a read name, as samtools markdup's --barcode-rgx reads it
#: (a POSIX extended regular expression, whose first group is the UMI): the
#: last field of the name, after an underscore or a colon, of bases A, C, G, T
#: or N, two UMIs joined by a + for dual UMIs. The suffix :<i><j> that
#: hicstuff's mapping mode cutsite gives the pairs it makes from a read pair
#: may follow it, and a mate suffix, /1 or /2, which bowtie2 and minimap2 keep
#: in the names of single reads (the BAM files of a Hi-C run).
UMI_REGEX = r"[_:]([ACGTN]+(\+[ACGTN]+)?)(:[0-9]+)?(/[12])?$"

#: The read names that carry a UMI, in the words of the errors that find none.
UMI_FORMATS = (
    "@<read>_<UMI> (umi_tools extract, autobcl2fastq) or @<read>:<UMI>, the 8th field of an "
    "Illumina name (BCL Convert)"
)

#: The UMI of a read name, as the run checks it before it maps anything, and
#: as hicstuff pipeline --umi reads it: after an underscore, as umi_tools
#: extract writes it, and autobcl2fastq with it (@<read>_<UMI>), or as the 8th
#: field of an Illumina name, as BCL Convert writes it (@<read>:<UMI>). Bases
#: after another colon, such as the index that ends a FASTQ comment joined to
#: the name (_1:N:0:ACGTACGT), are no UMI. In the names that carry one,
#: UMI_REGEX reads the same UMI: POSIX regular expressions, which have no
#: groups that do not capture, cannot tell samtools this rule and keep the
#: UMI their first group.
_UMI_NAME = re.compile(r"(?:_|^(?:[^:]*:){7})([ACGTN]+(?:\+[ACGTN]+)?)(?::[0-9]+)?(?:/[12])?\Z")


def read_umi(name: str) -> str | None:
    """The UMI at the end of a read name (_UMI_NAME), or None if it carries
    none.

    >>> read_umi("VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTACGTA")
    'ACGTACGTA'
    >>> read_umi("A00123:8:HV2KTDSXY:1:1101:1000:2000:ACGTAC+TTGANN")
    'ACGTAC+TTGANN'
    >>> read_umi("VH01234:12:AAAKWNFM5:1:1101:1000:2000") is None
    True
    >>> read_umi("VH01234:12:AAAKWNFM5:1:1101:1000:2000_1:N:0:ACGTACGT") is None
    True
    """
    match = _UMI_NAME.search(name)
    return match[1] if match else None


def first_read_name(path: Path) -> str | None:
    """The name of the first read of a FASTQ file, plain or compressed with
    gzip: its header up to the first space, without the @ and the /1 or /2
    that some files end it with, as the aligners name it. None if the file
    holds no read."""
    with open(path, "rb") as raw:
        compressed = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    with opener(path, "rt", errors="replace") as handle:
        header = handle.readline()
    if not header.startswith("@"):
        return None
    fields = header[1:].split(maxsplit=1)
    if not fields:
        return None
    return re.sub(r"/[12]$", "", fields[0])


def check_umis(
    fastqs: list[Path | None], *, cut_at: str | None = None, aligner: str = "the aligner"
) -> None:
    """Check that the first read of each FASTQ file carries a UMI at the end
    of its name, as the aligner writes it: cut at cut_at, if given, as STAR
    cuts read names at their first /. RuntimeError otherwise, naming the file
    and the read. Missing mates (None), and files without reads, are left out."""
    for path in fastqs:
        if path is None:
            continue
        name = first_read_name(path)
        if name is None:
            continue
        if read_umi(name) is None:
            raise RuntimeError(
                f"--umi removes the duplicates by UMI, but the reads of {path} carry none: its "
                f"first read is named {name}. The UMI ends the read name: {UMI_FORMATS}. Leave "
                "out --umi to remove the duplicates by their coordinates alone."
            )
        if cut_at and read_umi(name.split(cut_at, 1)[0]) is None:
            raise RuntimeError(
                f"--umi removes the duplicates by UMI, but {aligner} cuts read names at their "
                f"first {cut_at}, which leaves out the UMI of the reads of {path}: its first read "
                f"is named {name}. Name the reads with their UMI before any {cut_at}, or leave "
                "out --umi."
            )
