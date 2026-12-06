# The report's test data

`run/` is the output directory of seven runs of tinymapper on the test data,
one a mode, and ATAC-seq single-end too: `tinymapper -m ChIP -s tests/testChIP
-i tests/testChIP.input -g tests/R64-1-1/R64-1-1 -c tests/CBS138/CBS138`,
`-m ATAC -s tests/testATAC`, `-m ATAC -s tests/testATAC_se --extend-reads 500`,
`-m MNase -s tests/testMNase --MNaseSizes 70,250`, `-m RNA -s tests/testRNA`
(on a STAR index of R64-1-1), `-m HiC -s tests/testHiC --binning 2000
--restriction DpnII,HinfI` and `-m shotgun -s tests/testShotgun`, each with
`-t 4`, in the environment of `env/conda-lock.yml`.

It keeps what a run's report is made from, and no more: the runs' logs
(`logs/`), their statistics (`stats/`), their peaks (`peaks/`) and hicstuff's
report of the Hi-C run (`matrices/testHiC/`). The absolute paths in them were
made relative: `tests/…` for the test data, `results` for the output
directory.

`expected/` holds the reports that `tests/test_report.py` compares
`tinymapper-report`'s with, but for the lines that depend on where and when
they are written (`outdir`, `written` and `tinymapper_version`, written `-`).
After a change to the report, write them again and review the difference:

```bash
uv run tinymapper-report tests/report/run --outdir /tmp/reports --force
for txt in /tmp/reports/*.report.txt; do
  sed -E 's/^(outdir|written|tinymapper_version)( +).*$/\1\2-/' "$txt" \
    > "tests/report/expected/$(basename "$txt")"
done
git diff tests/report/expected
```

The install job of CI writes the reports of `run/` with the installed wheel.
