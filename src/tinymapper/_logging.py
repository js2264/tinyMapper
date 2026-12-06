"""The log file of a run (CONVENTIONS.md § 11), as hicstuff writes its own.

A run writes ``logs/<sample>.tinymapper_<YYYYMMDDHHMMSS>.log`` in its output
directory: a header, then one line per record. The header names the version,
the date the run started, its command line, then each of its parameters, as
given or by default, and ends with ``---``::

    ## tinymapper: v0.15.0 log file
    ## date: 2026-12-05 10:15:30
    ## cmd: tinymapper -m ChIP -s reads/JS001 -g genomes/W303/W303
    ## hash: 4K2Q7Z
    ## mode: ChIP
    ...
    ---
    2026-12-05,10:15:30 :: INFO :: Mapping sample reads to reference genome with bwa-mem2

Its last line says what the run wrote, and how long it took. A run is the only
command that writes a log file: ``tinymapper-report`` logs to stderr only.
"""

from __future__ import annotations

import logging
from collections.abc import Mapping
from datetime import datetime
from pathlib import Path

#: The format of a record, in the file and on stderr.
LOG_FORMAT = "%(asctime)s :: %(levelname)s :: %(message)s"
#: How a record writes its date.
DATE_FORMAT = "%Y-%m-%d,%H:%M:%S"
#: The logger every module of the package logs under.
LOGGER = "tinymapper"
#: The line that ends the header.
HEADER_END = "---"


def header_value(value: object) -> str:
    """A parameter as the header writes it: its text on one line, empty for
    none, true or false for a flag."""
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    return " ".join(str(value).split())


def write_header(
    path: Path,
    *,
    version: str,
    started: datetime,
    cmd: str,
    parameters: Mapping[str, object],
) -> None:
    """Write the log's header at *path*, replacing what was there.

    Parameters
    ----------
    path : Path
        The log file.
    version : str
        tinymapper's version.
    started : datetime
        When the run started, in local time.
    cmd : str
        The command line that started the run.
    parameters : Mapping
        Each parameter of the run, by the name of its option, in order.
    """
    lines = [
        f"## tinymapper: v{version} log file",
        f"## date: {started:%Y-%m-%d %H:%M:%S}",
        f"## cmd: {header_value(cmd)}",
    ]
    for key, value in parameters.items():
        lines.append(f"## {key}: {header_value(value)}".rstrip())
    lines.append(HEADER_END)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def read_header(path: Path) -> dict[str, str]:
    """The header of the log at *path*: its keys and their values, as text,
    the version under ``version``. An empty value is an empty string."""
    header: dict[str, str] = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line == HEADER_END:
                break
            if not line.startswith("## "):
                continue
            key, _, value = line[3:].partition(":")
            if key == "tinymapper":
                header["version"] = value.strip().removeprefix("v").removesuffix(" log file")
            else:
                header[key.strip()] = value.strip()
    return header


class LogFile(logging.FileHandler):
    """The handler of a run's log file, which keeps the level the package's
    logger had before it, for ``detach``."""

    def __init__(self, path: Path, previous_level: int) -> None:
        super().__init__(path, mode="a", encoding="utf-8")
        self.previous_level = previous_level


def attach(path: Path) -> LogFile:
    """Send the package's records, INFO and above, to the log file at *path*,
    after its header; return the handler, for ``detach``."""
    logger = logging.getLogger(LOGGER)
    handler = LogFile(path, previous_level=logger.level)
    handler.setLevel(logging.INFO)
    handler.setFormatter(logging.Formatter(LOG_FORMAT, datefmt=DATE_FORMAT))
    # The file always gets INFO, whatever stderr shows.
    if logger.getEffectiveLevel() > logging.INFO:
        logger.setLevel(logging.INFO)
    logger.addHandler(handler)
    return handler


def detach(handler: LogFile) -> None:
    """Stop writing the log file of ``attach``, and close it."""
    logger = logging.getLogger(LOGGER)
    logger.removeHandler(handler)
    logger.setLevel(handler.previous_level)
    handler.close()


def duration(seconds: float) -> str:
    """A duration as the log's last line writes it: ``0h 17m 31s``."""
    seconds = max(0, round(seconds))
    hours, rest = divmod(seconds, 3600)
    minutes, seconds = divmod(rest, 60)
    return f"{hours}h {minutes}m {seconds}s"


def to_seconds(text: str) -> int | None:
    """The seconds of a duration that ``duration`` wrote; None if it is not one."""
    try:
        hours, minutes, seconds = (int(part[:-1]) for part in text.split())
    except ValueError:
        return None
    return hours * 3600 + minutes * 60 + seconds
