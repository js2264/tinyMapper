"""The report of a run (tinymapper.report, tinymapper-report), written from
tests/report/run: the logs, the statistics, the peaks and hicstuff's report of
real runs of the test data, one a mode (and single-end ATAC-seq), their paths
made relative (tests/report/README.md)."""

from __future__ import annotations

import os
import re
import shutil
from pathlib import Path

import pytest
import yaml
from click.testing import CliRunner

from tinymapper._logging import read_header
from tinymapper.cli import report as report_command
from tinymapper.models import JobSpec
from tinymapper.report import (
    MQC_COLUMNS,
    find_runs,
    read_counts,
    read_flagstat,
    read_markdup,
    read_report,
    read_samtools_stats,
    read_sections,
    read_star_log,
    report_paths,
    spec_from_header,
    write_report,
    write_reports,
)
from tinymapper.runner import TinyMapperRunner

RUN = Path(__file__).parent / "report" / "run"
EXPECTED = Path(__file__).parent / "report" / "expected"
SAMPLES = ["testATAC", "testATAC_se", "testChIP", "testHiC", "testMNase", "testRNA", "testShotgun"]


@pytest.fixture(scope="module")
def written(tmp_path_factory) -> Path:
    """The fixture's reports, written once, beside it."""
    out = tmp_path_factory.mktemp("reports")
    write_reports(RUN, report_dir=out)
    return out


def _sections(out: Path, sample: str) -> dict:
    sections, tables = read_report(out / f"{sample}.report.txt")
    assert tables == {}
    return sections


def _log(sample: str) -> Path:
    (log,) = (RUN / "logs").glob(f"{sample}.tinymapper_*.log")
    return log


# ---------------------------------------------------------------------------
# The runs
# ---------------------------------------------------------------------------


def test_find_runs_finds_each_sample():
    runs = find_runs(RUN)
    assert [run.sample for run in runs] == SAMPLES
    (chip,) = find_runs(RUN, sample="tests/testChIP")
    assert (chip.spec.hash, chip.duration_s) == ("K67NGQ", 72)
    assert chip.outdir.is_absolute()


def test_find_runs_takes_the_newest_run_that_went_to_its_end(tmp_path):
    run = tmp_path / "run"
    shutil.copytree(RUN, run)
    log = _log("testChIP")
    header = log.read_text().split("---\n")[0] + "---\n"
    logs = run / "logs"
    (logs / "testChIP.tinymapper_20991231235959.log").write_text(
        header + "2099-12-31,23:59:59 :: ERROR :: Pipeline failed: no reads\n"
    )
    (logs / "testChIP.tinymapper_20991231235958.log").write_text(
        header.replace("## dry-run: false", "## dry-run: true")
        + "2099-12-31,23:59:58 :: INFO :: Pipeline completed successfully: "
        "nothing written (dry run) after 0h 0m 0s\n"
    )
    (logs / "notes.txt").write_text("not a log")
    (found,) = find_runs(run, sample="testChIP")
    assert found.log.name == log.name


def test_the_report_of_an_older_run_is_refused(tmp_path):
    run = tmp_path / "run"
    shutil.copytree(RUN, run)
    log = _log("testChIP")
    newer = run / "logs" / "testChIP.tinymapper_20991231235959.log"
    shutil.copy(log, newer)
    with pytest.raises(ValueError, match="is not the newest run of testChIP"):
        find_runs(run, log=run / "logs" / log.name)
    (found,) = find_runs(run, log=newer)
    assert found.log == newer
    # A run reports itself before its last line: the newest that went to its
    # end is then an older one.
    newer.write_text(newer.read_text().rsplit("\n", 2)[0] + "\n")
    (found,) = find_runs(run, log=newer)
    assert found.log == newer


def test_find_runs_needs_a_run_that_went_to_its_end(tmp_path):
    with pytest.raises(FileNotFoundError, match=r"tinymapper 0\.15\.0"):
        find_runs(tmp_path)
    with pytest.raises(FileNotFoundError, match="of testNone"):
        find_runs(RUN, sample="testNone")


def test_a_dry_run_has_no_report(tmp_path):
    log = tmp_path / "logs" / "testChIP.tinymapper_20261205000000.log"
    log.parent.mkdir()
    log.write_text(_log("testChIP").read_text().replace("## dry-run: false", "## dry-run: true"))
    with pytest.raises(ValueError, match="dry run"):
        find_runs(tmp_path, log=log)


def test_spec_from_header():
    spec = spec_from_header(read_header(_log("testChIP")), RUN)
    assert isinstance(spec, JobSpec)
    assert (spec.sample_base, spec.input_base, spec.spikein_base) == (
        "testChIP",
        "testChIP.input",
        "CBS138",
    )
    assert (spec.threads, spec.output, spec.keep_duplicates) == (4, RUN, False)
    atac_se = spec_from_header(read_header(_log("testATAC_se")), RUN)
    assert atac_se.extend_reads_len == 500


def test_the_report_says_whether_duplicates_were_told_by_umi(tmp_path):
    """The run's header has umi, which the section run gives: false in the
    logs of the runs before --umi, which have none."""
    assert "umi" not in read_header(_log("testChIP"))
    assert spec_from_header(read_header(_log("testChIP")), RUN).umi is False
    run = tmp_path / "run"
    shutil.copytree(RUN, run)
    (log,) = (run / "logs").glob("testChIP.tinymapper_*.log")
    log.write_text(
        log.read_text().replace("## duplicates: false\n", "## duplicates: false\n## umi: true\n")
    )
    assert spec_from_header(read_header(log), run).umi is True
    write_reports(run, sample="testChIP", report_dir=tmp_path / "reports")
    assert _sections(tmp_path / "reports", "testChIP")["run"]["umi"] == "true"


def test_spec_from_header_needs_a_tinymapper_log(tmp_path):
    with pytest.raises(ValueError, match="no mode"):
        spec_from_header({"sample": "reads/JS001"}, tmp_path)


# ---------------------------------------------------------------------------
# The programs' statistics
# ---------------------------------------------------------------------------


def test_the_readers_of_the_statistics():
    stats = RUN / "stats" / "testChIP"
    assert read_flagstat(stats / "testChIP.flagstat.txt")["primary"] == 400000
    summary, sizes = read_samtools_stats(stats / "testChIP.stats.txt")
    assert summary["reads mapped"] == 202949
    assert sizes[0][0] >= 0
    assert read_markdup(stats / "testChIP.markdup.txt")["DUPLICATE PRIMARY TOTAL"] == 1606
    assert read_counts(stats / "testChIP.counts.txt")["reads_in_peaks"] == 18809
    star = read_star_log(RUN / "stats" / "testRNA" / "testRNA.Log.final.out")
    assert star["Number of input reads"] == 100000
    assert star["Uniquely mapped reads %"] == pytest.approx(82.24)
    hicstuff = read_sections(RUN / "matrices" / "testHiC" / "testHiC.report.txt")
    assert hicstuff["report"]["sample"] == "testHiC"


def test_the_readers_of_missing_files(tmp_path):
    missing = tmp_path / "missing.txt"
    assert read_flagstat(missing) == {}
    assert read_samtools_stats(missing) == ({}, [])
    assert read_markdup(missing) == {}
    assert read_star_log(missing) == {}
    assert read_counts(missing) == {}
    assert read_sections(missing) == {}


# ---------------------------------------------------------------------------
# The reports
# ---------------------------------------------------------------------------


def test_every_sample_has_its_report(written):
    for sample in SAMPLES:
        for path in report_paths(written, sample):
            assert path.is_file(), path


#: The lines of a report.txt that depend on where and when it is written.
_WRITTEN = re.compile(r"(?m)^(outdir|written|tinymapper_version)( +).*$")


@pytest.mark.parametrize("sample", SAMPLES)
def test_the_report_is_the_expected_one(written, sample):
    """Each report.txt, as tests/report/expected/ keeps it (tests/report/README.md
    says how to write it again), but for where and when it was written."""
    text = (written / f"{sample}.report.txt").read_text()
    expected = (EXPECTED / f"{sample}.report.txt").read_text()
    assert _WRITTEN.sub(r"\1\2-", text) == expected


def test_the_report_of_a_chip_seq_run(written):
    sections = _sections(written, "testChIP")
    assert sections["report"]["sample"] == "testChIP"
    assert sections["report"]["outdir"] == str(RUN.absolute())
    run = sections["run"]
    assert (run["mode"], run["hash"], run["duration_s"]) == ("ChIP", "K67NGQ", "72")
    assert run["input"] == "tests/testChIP.input"
    assert sections["commands"]["tinymapper"].startswith("tinymapper -m ChIP ")
    assert sections["reads"] == {
        "paired": "true",
        "reads": "400000",
        "mapped": "258025",
        "mapped_pct": "64.51",
        "kept": "202949",
        "kept_pct": "50.74",
        "duplicates": "1606",
        "duplicates_pct": "0.68",
    }
    assert sections["input"]["reads"] == "200000"
    calibration = sections["calibration"]
    assert (calibration["spikein"], calibration["sample_spikein_pct"]) == ("CBS138", "25.65")
    assert float(calibration["scaling_factor"]) == pytest.approx(6.188, abs=1e-3)
    peaks = sections["peaks"]
    assert (peaks["peaks"], peaks["frip_pct"]) == ("293", "9.27")
    assert peaks["file"] == (
        "peaks/testChIP/testChIP_vs-testChIP.input_genome-R64-1-1_K67NGQ_peaks.narrowPeak"
    )
    assert sections["files"]["log"] == f"logs/{_log('testChIP').name}"


def test_the_report_of_an_atac_seq_run(written):
    sections = _sections(written, "testATAC")
    assert sections["peaks"]["frip_pct"] == "25.28"
    assert sections["fragments"] == {
        "pairs": "45373",
        "median_bp": "293",
        "mean_bp": "317.1",
        "sd_bp": "112.3",
    }


def test_the_report_of_a_single_end_run(written):
    sections = _sections(written, "testATAC_se")
    assert sections["reads"]["paired"] == "false"
    assert sections["run"]["extend_reads"] == "500"
    assert set(sections["fragments"].values()) == {None}
    assert "plot-fragments" not in (written / "testATAC_se.report.html").read_text()


def test_the_report_of_an_mnase_seq_run(written):
    sections = _sections(written, "testMNase")
    fragments = sections["fragments"]
    assert (fragments["window_min_bp"], fragments["window_max_bp"]) == ("70", "250")
    assert fragments["in_window_pct"] == "80.16"
    assert "peaks" not in sections
    assert "plot-fragments" in (written / "testMNase.report.html").read_text()


def test_the_report_of_an_rna_seq_run(written):
    sections = _sections(written, "testRNA")
    # STAR's log counts the reads, a pair as one: the report, as two
    assert (sections["reads"]["reads"], sections["reads"]["mapped_pct"]) == ("200000", "90.09")
    assert sections["strands"] == {"forward": "85290", "reverse": "74806", "forward_pct": "53.27"}


def test_the_report_of_a_hi_c_run_links_to_hicstuff_s(written):
    sections = _sections(written, "testHiC")
    hicstuff = sections["hicstuff"]
    assert (hicstuff["version"], hicstuff["trans_ratio"]) == ("4.1.0", "0.2218")
    # The enzymes hicstuff cut the genome with, as its report says
    assert (sections["run"]["restriction"], hicstuff["enzyme"]) == ("DpnII,HinfI", "DpnII,HinfI")
    assert hicstuff["report"] == "matrices/testHiC/testHiC.report.html"
    # A pair is two reads
    assert (sections["reads"]["reads"], sections["reads"]["kept"]) == ("200000", "103990")
    assert sections["files"]["bam"] is None
    page = (written / "testHiC.report.html").read_text()
    link = os.path.relpath(RUN / "matrices" / "testHiC" / "testHiC.report.html", written)
    assert f'href="{link}"' in page


def test_the_report_of_a_hi_c_run_whose_enzymes_hicstuff_inferred(tmp_path):
    """A run given no --restriction leaves the enzymes to hicstuff, which
    infers them from the reads: the section run has none, the section hicstuff
    those hicstuff's report says it cut the genome with."""
    run = tmp_path / "run"
    shutil.copytree(RUN, run)
    (log,) = (run / "logs").glob("testHiC.tinymapper_*.log")
    text = log.read_text()
    log.write_text(
        text.replace(" --restriction DpnII,HinfI", "").replace(
            "## restriction: DpnII,HinfI\n", "## restriction:\n"
        )
    )
    assert read_header(log)["restriction"] == ""
    write_reports(run, sample="testHiC", report_dir=tmp_path / "reports")
    sections = _sections(tmp_path / "reports", "testHiC")
    assert sections["run"]["restriction"] is None
    assert sections["hicstuff"]["enzyme"] == "DpnII,HinfI"
    page = (tmp_path / "reports" / "testHiC.report.html").read_text()
    assert "Enzymes" in page and "DpnII,HinfI" in page


def test_the_report_of_a_shotgun_run(written):
    sections = _sections(written, "testShotgun")
    assert set(sections) == {"report", "run", "commands", "reads", "files"}
    assert sections["run"]["as_single_end"] == "false"


def test_the_multiqc_file_declares_every_column(written):
    keys = [key for key, _section, _config in MQC_COLUMNS]
    for sample in SAMPLES:
        mqc = yaml.safe_load((written / f"{sample}.report_mqc.yaml").read_text())
        assert mqc["id"] == "tinymapper"
        assert [next(iter(column)) for column in mqc["pconfig"]] == keys
        assert list(mqc["data"]) == [sample]
    hic = yaml.safe_load((written / "testHiC.report_mqc.yaml").read_text())
    assert set(hic["data"]["testHiC"]) == {"reads", "mapped_pct", "kept_pct", "duplicates_pct"}


def test_the_page_has_the_sections_of_the_mode(written):
    page = (written / "testChIP.report.html").read_text()
    for section in ("reads", "input", "calibration", "peaks"):
        assert f'id="{section}"' in page
    assert 'id="fragments"' not in page
    assert "plot-reads" in page


def test_an_existing_report_is_refused_without_force(tmp_path):
    write_report(RUN, sample="testShotgun", report_dir=tmp_path)
    with pytest.raises(FileExistsError, match="--force"):
        write_report(RUN, sample="testShotgun", report_dir=tmp_path)
    write_report(RUN, sample="testShotgun", report_dir=tmp_path, force=True)


def test_reports_are_refused_before_any_is_written(tmp_path):
    write_report(RUN, sample="testShotgun", report_dir=tmp_path)
    with pytest.raises(FileExistsError):
        write_reports(RUN, report_dir=tmp_path)
    assert len(list(tmp_path.iterdir())) == 3


def test_write_report_writes_one_sample_s(tmp_path):
    with pytest.raises(ValueError, match="several samples"):
        write_report(RUN, report_dir=tmp_path)


def test_a_run_writes_its_report_at_its_end(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr("tinymapper.report.write_report", lambda *a, **k: calls.append(k))
    spec = JobSpec(mode="chip", sample="reads/JS001", genome="genome/W303", output=tmp_path)
    TinyMapperRunner(spec)._write_report(12.4)
    assert calls[0]["duration_s"] == 12
    assert calls[0]["force"] is True


def test_a_report_that_fails_is_a_warning(tmp_path, monkeypatch, caplog):
    def fail(*args, **kwargs):
        raise FileNotFoundError("no log")

    monkeypatch.setattr("tinymapper.report.write_report", fail)
    spec = JobSpec(mode="chip", sample="reads/JS001", genome="genome/W303", output=tmp_path)
    TinyMapperRunner(spec)._write_report(1)
    assert "The report could not be written: no log" in caplog.text


# ---------------------------------------------------------------------------
# tinymapper-report
# ---------------------------------------------------------------------------


def test_tinymapper_report(tmp_path):
    args = [str(RUN), "--outdir", str(tmp_path), "--sample", "testMNase"]
    result = CliRunner().invoke(report_command, args)
    assert result.exit_code == 0, result.output
    assert sorted(path.name for path in tmp_path.iterdir()) == [
        "testMNase.report.html",
        "testMNase.report.txt",
        "testMNase.report_mqc.yaml",
    ]
    again = CliRunner().invoke(report_command, args)
    assert again.exit_code == 1
    assert "--force" in again.output
    forced = CliRunner().invoke(
        report_command, [str(RUN), "-o", str(tmp_path), "-s", "testMNase", "-F"]
    )
    assert forced.exit_code == 0, forced.output


def test_tinymapper_report_of_one_log(tmp_path):
    args = [str(RUN), "--log", str(_log("testRNA")), "-o", str(tmp_path)]
    result = CliRunner().invoke(report_command, args)
    assert result.exit_code == 0, result.output
    assert [path.name for path in tmp_path.glob("*.report.txt")] == ["testRNA.report.txt"]


def test_tinymapper_report_of_a_directory_without_runs(tmp_path):
    result = CliRunner().invoke(report_command, [str(tmp_path)])
    assert result.exit_code == 1
    assert "No log" in result.output


def test_tinymapper_report_version():
    result = CliRunner().invoke(report_command, ["--version"])
    assert result.exit_code == 0
    assert result.output.startswith("tinymapper-report")
