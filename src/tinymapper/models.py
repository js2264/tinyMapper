"""Typed job specification for tinyMapper.

All parameters map 1-to-1 to tinyMapper.sh CLI flags.
"""

from __future__ import annotations

import random
import shlex
import string
from enum import Enum
from pathlib import Path

from pydantic import BaseModel, field_validator, model_validator

from tinymapper._umi import UMI_REGEX


class TinyMapperMode(str, Enum):
    """Supported mapping modes (matches tinyMapper.sh case-sensitive values).

    MicroC is a Hi-C run of a Micro-C library, digested with MNase:
    hicstuff pipeline with --enzyme mnase (see tinymapper.modes.hic).
    """

    chip = "ChIP"
    rna = "RNA"
    atac = "ATAC"
    mnase = "MNase"
    hic = "HiC"
    microc = "MicroC"
    shotgun = "shotgun"


_MODE_ALIASES: dict[str, str] = {
    "chip": "ChIP",
    "rna": "RNA",
    "atac": "ATAC",
    "mnase": "MNase",
    "hic": "HiC",
    "microc": "MicroC",
    "micro-c": "MicroC",
    "shotgun": "shotgun",
}

#: The options of hicstuff pipeline by default (--hicstuff): its mapping mode
#: 5spm (bwa mem -5SPM), the default since 0.15.0, which hicstuff 4.1.0 added,
#: and which builds bwa's index when a genome has none.
HICSTUFF_OPTS = "--mapping 5spm --duplicates --filter --plot --no-cleanup"
#: The default of --hicstuff for a restriction that cuts at no site (mnase,
#: dnase or a chunk size), as a Micro-C run's: without --filter, which hicstuff
#: refuses with one, as it filters the uncuts and loops of restriction
#: fragments.
HICSTUFF_OPTS_NO_SITES = "--mapping 5spm --duplicates --plot --no-cleanup"
#: The restriction enzymes by default (--restriction): none, which hicstuff
#: pipeline, given no --enzyme, infers from the reads (hicstuff 4.2.0 or
#: newer). tinymapper 0.14.21 to 0.15.1 gave it HpaII,HinfI, and before them
#: DpnII,HinfI.
RESTRICTION = ""
#: The nucleases hicstuff pipeline takes as --enzyme, in any case, which cut
#: the genome at no site, as a chunk size does.
NUCLEASES = ("mnase", "dnase")
#: The enzyme of a Micro-C library (-m MicroC).
MICROC_ENZYME = "mnase"


def cuts_at_no_site(restriction: str) -> bool:
    """Whether a --restriction cuts the genome at no site: mnase or dnase, in
    any case, or a chunk size (digits), as hicstuff's pipeline tells it. No
    restriction, which hicstuff infers from the reads, is not one."""
    name = restriction.strip()
    return name.isdigit() or name.lower() in NUCLEASES


def option_value(tokens: list[str], *names: str) -> str | None:
    """The value of the last of the options *names* among *tokens*, as click
    reads them: the last one given wins."""
    value = None
    for index, token in enumerate(tokens):
        for name in names:
            if token == name and index + 1 < len(tokens):
                value = tokens[index + 1]
            elif name.startswith("--") and token.startswith(f"{name}="):
                value = token.split("=", 1)[1]
    return value


def _generate_hash() -> str:
    """Generate a 6-character uppercase-alphanumeric hash (matches tinyMapper.sh)."""
    return "".join(random.choices(string.ascii_uppercase + string.digits, k=6))


class JobSpec(BaseModel):
    """Complete specification for a single tinyMapper run.

    All field names and defaults mirror tinyMapper.sh variables.
    """

    model_config = {"populate_by_name": True}

    # ---- Required ----
    mode: TinyMapperMode
    sample: str
    genome: str

    # ---- Core optional ----
    output: Path = Path("results")
    input: str = ""  # --input / -i
    calibration: str = ""  # --calibration / -c  (spikein genome prefix)
    threads: int = 8

    # ---- Alignment / filtering ----
    alignment: str = ""
    filter_opts: str = "-f 0x001 -f 0x002 -F 0x004 -F 0x008 -q 10"
    blacklist: str = ""
    gsize: str = "13000000"
    keep_duplicates: bool = False  # --duplicates flag
    umi: bool = False  # --umi flag: duplicates by UMI
    keep_intermediate: bool = False  # --keepIntermediate flag

    # ---- HiC-specific (HiC and MicroC) ----
    hicstuff_opts: str = HICSTUFF_OPTS
    # none by default, which hicstuff infers from the reads; mnase for MicroC,
    # which takes no other
    restriction: str = RESTRICTION
    binning: str = "500"
    # cooler balance's arguments, as hicstuff's --balancing-args: none by
    # default, cooler balance's defaults (unused before 0.15.0).
    balance_opts: str = ""

    # ---- MNase-specific ----
    mnase_sizes: str = "130,200"

    # ---- Track generation ----
    extend_reads_len: int | None = None  # --extendReads value for single-end bamCoverage/bamCompare

    # ---- Shotgun-specific ----
    as_single_end: bool = False  # --as-single-end: cat R1+R2 and map as SE (legacy shotgun)

    # ---- Runtime (not CLI flags) ----
    hash: str = ""  # populated in model_post_init
    dry_run: bool = False

    def model_post_init(self, __context: object) -> None:
        if not self.hash:
            object.__setattr__(self, "hash", _generate_hash())

    # ------------------------------------------------------------------ #
    #  Validators                                                          #
    # ------------------------------------------------------------------ #

    @field_validator("mode", mode="before")
    @classmethod
    def normalise_mode(cls, v: str) -> str:
        """Accept case-insensitive mode names (chip → ChIP, hic → HiC, etc.)."""
        return _MODE_ALIASES.get(str(v).lower(), v)

    @field_validator("restriction", mode="after")
    @classmethod
    def _strip_restriction(cls, v: str) -> str:
        """A blank --restriction is none: hicstuff infers the enzymes."""
        return v.strip()

    @model_validator(mode="after")
    def _check_calibration_requires_input(self) -> JobSpec:
        if self.calibration and not self.input:
            raise ValueError("--calibration requires --input to also be provided")
        return self

    @model_validator(mode="after")
    def _check_umi_removes_duplicates(self) -> JobSpec:
        """--umi removes the duplicates by UMI, which --duplicates keeps."""
        if self.umi and self.keep_duplicates:
            raise ValueError(
                "--umi removes the duplicates by UMI, and --duplicates keeps them: give one of them"
            )
        return self

    @model_validator(mode="after")
    def _hicstuff_defaults(self) -> JobSpec:
        """A Micro-C library is digested with MNase: its restriction is mnase,
        and --restriction, left out, becomes it; another enzyme, given to
        --restriction or as --hicstuff's own --enzyme, is refused. A Hi-C run whose
        restriction cuts at no site, as a Micro-C run's, has --hicstuff's
        default without --filter, which hicstuff refuses with it."""
        if self.mode == TinyMapperMode.microc:
            if not self.restriction.strip():
                self.restriction = MICROC_ENZYME
            elif self.restriction.strip().lower() != MICROC_ENZYME:
                raise ValueError(
                    f"-m MicroC maps a library digested with MNase (hicstuff pipeline --enzyme "
                    f"mnase), not with --restriction {self.restriction}: leave out "
                    f"--restriction, or map with -m HiC --restriction {self.restriction}"
                )
            enzyme = option_value(shlex.split(self.hicstuff_opts), "--enzyme", "-e")
            if enzyme is not None and enzyme.strip().lower() != MICROC_ENZYME:
                raise ValueError(
                    f"-m MicroC maps a library digested with MNase (hicstuff pipeline --enzyme "
                    f"mnase), not with --hicstuff's --enzyme {enzyme}: leave it out of "
                    f"--hicstuff, or map with -m HiC --restriction {enzyme}"
                )
        if (
            self.is_hic
            and self.hicstuff_opts == HICSTUFF_OPTS
            and cuts_at_no_site(self.restriction)
        ):
            self.hicstuff_opts = HICSTUFF_OPTS_NO_SITES
        return self

    # ------------------------------------------------------------------ #
    #  Derived properties                                                  #
    # ------------------------------------------------------------------ #

    @property
    def sample_base(self) -> str:
        return Path(self.sample).name

    @property
    def input_base(self) -> str:
        return Path(self.input).name if self.input else ""

    @property
    def genome_base(self) -> str:
        return Path(self.genome).name

    @property
    def spikein_base(self) -> str:
        return Path(self.calibration).name if self.calibration else ""

    @property
    def do_input(self) -> bool:
        return bool(self.input)

    @property
    def do_calibration(self) -> bool:
        return bool(self.calibration)

    @property
    def do_peaks(self) -> bool:
        return self.mode in (TinyMapperMode.chip, TinyMapperMode.atac)

    @property
    def is_hic(self) -> bool:
        """Whether hicstuff pipeline maps the run: Hi-C, and Micro-C, a Hi-C
        library digested with MNase."""
        return self.mode in (TinyMapperMode.hic, TinyMapperMode.microc)

    @property
    def remove_duplicates_flag(self) -> str:
        """samtools markdup -r flag (empty string when keeping dups)."""
        return "" if self.keep_duplicates else "-r"

    @property
    def markdup_umi_option(self) -> str:
        """samtools markdup's option that tells duplicates by UMI with --umi:
        reads at the same coordinates are duplicates only if their names end
        with the same UMI (tinymapper._umi). Empty without --umi."""
        return f"--barcode-rgx {shlex.quote(UMI_REGEX)} " if self.umi else ""

    @property
    def exclude_duplicates_flag(self) -> str:
        """deepTools option skipping reads flagged as duplicates (empty when keeping dups).

        Replaces ``--ignoreDuplicates``, which deepTools 4.0 removed.  Every BAM
        reaching a track step has been through ``samtools markdup`` first:
        paired-end BAMs have their duplicates removed (so this is a no-op),
        single-end and RNA BAMs have them flagged (0x400) and this skips them.
        """
        return "" if self.keep_duplicates else "--samFlagExclude 1024"

    @property
    def blacklist_options(self) -> str:
        """bamCoverage --blackListFileName option."""
        return f"--blackListFileName {self.blacklist}" if self.blacklist else ""

    @property
    def samtools_thread_opts(self) -> str:
        return f"-@ {self.threads} --output-fmt bam"

    @property
    def mnase_min_size(self) -> str:
        return self.mnase_sizes.split(",")[0]

    @property
    def mnase_max_size(self) -> str:
        return self.mnase_sizes.split(",")[1]

    @property
    def hic_base_rez(self) -> str:
        """Lowest resolution bin for HiC (first value in comma-separated list)."""
        return self.binning.split(",")[0]

    # ------------------------------------------------------------------ #
    #  Round-trip serialisation                                            #
    # ------------------------------------------------------------------ #

    def to_cli_args(self) -> list[str]:
        """Return the equivalent tinyMapper.sh long-form argument list."""
        args: list[str] = [
            "--mode",
            self.mode.value,
            "--sample",
            self.sample,
            "--genome",
            self.genome,
            "--output",
            str(self.output),
            "--threads",
            str(self.threads),
        ]
        if self.input:
            args += ["--input", self.input]
        if self.calibration:
            args += ["--calibration", self.calibration]
        if self.alignment:
            args += ["--alignment", self.alignment]
        if self.filter_opts != "-f 0x001 -f 0x002 -F 0x004 -F 0x008 -q 10":
            args += ["--filter", self.filter_opts]
        if self.blacklist:
            args += ["--blacklist", self.blacklist]
        if self.gsize != "13000000":
            args += ["--gsize", self.gsize]
        if self.keep_duplicates:
            args.append("--duplicates")
        if self.umi:
            args.append("--umi")
        if self.keep_intermediate:
            args.append("--keepIntermediate")
        if self.is_hic:
            args += ["--hicstuff", self.hicstuff_opts]
            if self.restriction:
                args += ["--restriction", self.restriction]
            args += ["--binning", self.binning]
            if self.balance_opts:
                args += ["--balance", self.balance_opts]
        if self.mode == TinyMapperMode.mnase:
            args += ["--MNaseSizes", self.mnase_sizes]
        if self.extend_reads_len is not None:
            args += ["--extend-reads", str(self.extend_reads_len)]
        if self.as_single_end:
            args.append("--as-single-end")
        return args
