"""The log file of a run (tinymapper._logging): its header, as hicstuff writes
its own, its records and its last line's duration (CONVENTIONS.md § 11)."""

from __future__ import annotations

import logging
import re
from datetime import datetime

import pytest

from tinymapper._logging import (
    attach,
    detach,
    duration,
    header_value,
    read_header,
    to_seconds,
    write_header,
)


def test_the_header_reads_back(tmp_path):
    log = tmp_path / "logs" / "JS001.tinymapper_20261205101530.log"
    write_header(
        log,
        version="0.15.0",
        started=datetime(2026, 12, 5, 10, 15, 30),
        cmd="tinymapper -m ChIP\n  -s reads/JS001",
        parameters={"hash": "4K2Q7Z", "input": None, "duplicates": False, "filter": "-q\t10"},
    )
    assert log.read_text().splitlines() == [
        "## tinymapper: v0.15.0 log file",
        "## date: 2026-12-05 10:15:30",
        "## cmd: tinymapper -m ChIP -s reads/JS001",
        "## hash: 4K2Q7Z",
        "## input:",
        "## duplicates: false",
        "## filter: -q 10",
        "---",
    ]
    assert read_header(log) == {
        "version": "0.15.0",
        "date": "2026-12-05 10:15:30",
        "cmd": "tinymapper -m ChIP -s reads/JS001",
        "hash": "4K2Q7Z",
        "input": "",
        "duplicates": "false",
        "filter": "-q 10",
    }


def test_the_header_ends_at_its_line(tmp_path):
    log = tmp_path / "run.log"
    log.write_text("## mode: ChIP\n---\n## mode: RNA\n")
    assert read_header(log) == {"mode": "ChIP"}


@pytest.mark.parametrize(
    ("value", "text"), [(None, ""), (True, "true"), (False, "false"), (4, "4"), ("a\n b", "a b")]
)
def test_header_value(value, text):
    assert header_value(value) == text


def test_the_records_follow_the_header(tmp_path):
    log = tmp_path / "run.log"
    write_header(log, version="0.15.0", started=datetime.now(), cmd="tinymapper", parameters={})
    package = logging.getLogger("tinymapper")
    level = package.level
    package.setLevel(logging.WARNING)
    handler = attach(log)
    try:
        logging.getLogger("tinymapper.modes.chip").info("Mapping sample reads")
        logging.getLogger("tinymapper.modes.chip").debug("not in the file")
    finally:
        detach(handler)
    assert package.level == logging.WARNING
    package.setLevel(level)
    lines = log.read_text().splitlines()
    assert lines[3] == "---"
    assert re.fullmatch(r"\d{4}-\d\d-\d\d,\d\d:\d\d:\d\d :: INFO :: Mapping sample reads", lines[4])
    assert len(lines) == 5


@pytest.mark.parametrize(
    ("seconds", "text"),
    [(0, "0h 0m 0s"), (1051.4, "0h 17m 31s"), (93661, "26h 1m 1s"), (-2, "0h 0m 0s")],
)
def test_durations(seconds, text):
    assert duration(seconds) == text
    assert to_seconds(text) == max(0, round(seconds))


def test_a_text_that_is_no_duration():
    assert to_seconds("a while") is None
