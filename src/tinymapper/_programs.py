"""The programs a run runs, which its log names with their paths and versions.

tinyMapper.sh named them after its log's header, ``samtools : <path>
(version: 1.21)``; a run names them after its first records, one a line::

    2026-12-15,10:15:31 :: INFO :: samtools: /opt/envs/tinymapper/bin/samtools (version 1.21)

A program says its version when asked (``--version``, ``bwa-mem2 version``),
or with its usage (bwa, bedGraphToBigWig); the first version its output gives,
on stdout then on stderr, is the program's. A dry run names their paths alone:
it runs no program, not even to ask its version.
"""

from __future__ import annotations

import logging
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor

from tinymapper.models import JobSpec, TinyMapperMode

logger = logging.getLogger(__name__)

#: The arguments that make a program print its version, when not --version:
#: bwa and bedGraphToBigWig print it with their usage, without arguments.
VERSION_ARGS: dict[str, tuple[str, ...]] = {
    "bwa-mem2": ("version",),
    "bwa": (),
    "bedGraphToBigWig": (),
}
#: How long a program may take to print its version, in seconds.
VERSION_TIMEOUT = 60
#: A version after its keyword: ``version 2.5.4``, ``Version: 0.7.18``, ``v 2.10``.
_AFTER_KEYWORD = re.compile(r"\b(?:version|v)\b[\s:]*v?(\d[\w.+-]*)", re.IGNORECASE)
#: A word that is a version: ``1.21``, ``2.7.11b``, ``v2.31.1``, ``0.7.18-r1243``.
_VERSION = re.compile(r"v?(\d+(?:\.\d+)+[\w.+-]*)")
#: What surrounds a version in a line, which is not part of it.
_AROUND = ",;:()[]{}<>'\""
#: The first samtools whose markdup tells duplicates by UMI (--barcode-rgx),
#: which a run with --umi gives it: samtools 1.15.1 has no such option.
SAMTOOLS_UMI = (1, 16)


def required_programs(spec: JobSpec) -> list[str]:
    """The programs a run cannot start without, which it checks before it
    starts: its mode's, and macs3 for its peaks (ChIP-seq, ATAC-seq)."""
    if spec.mode == TinyMapperMode.rna:
        required = ["STAR", "samtools", "bamCoverage"]
    elif spec.is_hic:
        required = ["hicstuff", "samtools", "bedtools", "bedGraphToBigWig"]
    else:
        required = ["bwa-mem2", "samtools", "bamCoverage"]
    if spec.do_peaks:
        required.append("macs3")
    return required


def run_programs(spec: JobSpec, paired: bool) -> list[str]:
    """The programs a run runs, which its log names: the required ones, then
    bamCompare for a ChIP-seq run with an input, hicstuff for the nucleosomes
    of a paired-end MNase-seq run, and for a Hi-C run the aligner hicstuff
    runs from the PATH, if it is known (hicstuff_aligner_program), and
    juicer_tools, which writes its .hic map when it is on the PATH."""
    programs = required_programs(spec)
    if spec.mode == TinyMapperMode.chip and spec.do_input:
        programs.append("bamCompare")
    if spec.mode == TinyMapperMode.mnase and paired:
        programs.append("hicstuff")
    if spec.is_hic:
        from tinymapper.modes.hic import hicstuff_aligner_program

        aligner = hicstuff_aligner_program(spec.hicstuff_opts)
        if aligner is not None:
            programs.append(aligner)
        programs.append("juicer_tools")
    return list(dict.fromkeys(programs))


def parse_version(text: str) -> str | None:
    """The first version of *text*, a program's output, line by line: after
    a keyword (``version 2.5.4``, ``v 2.10``), else a word that is one
    (``samtools 1.21``, ``bedtools v2.31.1``); None if it gives none."""
    for line in text.splitlines():
        found = _AFTER_KEYWORD.search(line)
        if found:
            return found.group(1).rstrip(".+-")
        for word in line.split():
            found = _VERSION.fullmatch(word.strip(_AROUND))
            if found:
                return found.group(1).rstrip(".+-")
    return None


def program_version(name: str, path: str) -> str | None:
    """The version of the program *name*, at *path*, as it prints it; None if
    it prints none, cannot start, or takes more than VERSION_TIMEOUT seconds."""
    args = VERSION_ARGS.get(name, ("--version",))
    try:
        result = subprocess.run(
            [path, *args],
            capture_output=True,
            encoding="utf-8",
            errors="replace",
            stdin=subprocess.DEVNULL,
            timeout=VERSION_TIMEOUT,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    return parse_version(result.stdout) or parse_version(result.stderr)


def version_numbers(version: str | None) -> tuple[int, ...] | None:
    """The numbers that start a version, to compare them: ``1.16.1`` gives
    (1, 16, 1), ``1.24`` (1, 24), ``2.7.11b`` (2, 7, 11); None if it starts
    with none."""
    found = re.match(r"\d+(?:\.\d+)*", version or "")
    return tuple(int(part) for part in found.group().split(".")) if found else None


def check_samtools(spec: JobSpec) -> None:
    """Refuse, before the run starts, a run with --umi whose samtools is older
    than SAMTOOLS_UMI: its markdup has no --barcode-rgx, at which the run would
    stop once its reads are mapped. A samtools that tells no version is left
    to run, and a dry run, which runs no program, is not checked; a missing
    one is told by the check of the programs the run needs."""
    if not spec.umi or spec.dry_run:
        return
    path = shutil.which("samtools")
    if path is None:
        return
    version = program_version("samtools", path)
    numbers = version_numbers(version)
    if numbers is None or numbers >= SAMTOOLS_UMI:
        return
    needed = ".".join(str(part) for part in SAMTOOLS_UMI)
    raise RuntimeError(
        f"samtools {version} cannot tell duplicates by UMI (--umi): its markdup has no "
        f"--barcode-rgx, which samtools {needed} added. Use the samtools of the conda "
        f"environment, or another {needed} or newer, or map without --umi."
    )


def log_programs(spec: JobSpec, paired: bool) -> None:
    """Log the path of each program the run runs that is on the PATH, and its
    version, which the programs are asked for together; a dry run logs their
    paths alone."""
    found = [(name, path) for name in run_programs(spec, paired) if (path := shutil.which(name))]
    if not found:
        return
    if spec.dry_run:
        for name, path in found:
            logger.info("%s: %s", name, path)
        return
    with ThreadPoolExecutor(max_workers=len(found)) as pool:
        versions = list(pool.map(lambda program: program_version(*program), found))
    for (name, path), version in zip(found, versions, strict=True):
        logger.info("%s: %s (version %s)", name, path, version or "unknown")
