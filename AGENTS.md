# Working on tinymapper

The instructions for coding agents, here and nowhere else (CONVENTIONS.md
§ 21): Copilot and Claude Code read this file. Do not add a `CLAUDE.md`, which
would switch Claude Code off reading it; a personal one holding the line
`@AGENTS.md` is ignored by git.

Map and process ChIP-seq, RNA-seq, ATAC-seq, MNase-seq, Hi-C and shotgun reads. Read [README.md](README.md) and the
[documentation](https://js2264.github.io/tinyMapper/) first; the project's conventions are
[koszullab/.github's CONVENTIONS.md](https://github.com/koszullab/.github/blob/main/CONVENTIONS.md).

tinymapper runs other programs (bwa-mem2, STAR, samtools, deepTools, MACS3,
hicstuff) one sample at a time; it maps and calls nothing itself. The
programs come from the conda environment, `env/conda-lock.yml`, not from uv.

## Commands

```bash
uv sync                                         # the environment
uv run pytest                                   # the tests, with coverage
uv run ruff check . && uv run ruff format .     # lint and format
uv run ty check src                             # types
uv run pre-commit install                       # the hooks
uv run --only-group docs zensical serve         # the documentation, at http://localhost:8000
uv run bump-my-version bump minor               # a release (docs/contributing.md)
```

The integration tests run the programs, in the conda environment
(docs/contributing.md, "The programs, and the integration tests"):

```bash
micromamba create -n tinymapper-dev -f env/conda-lock.yml -y
micromamba run -n tinymapper-dev pip install --no-deps -e .
micromamba run -n tinymapper-dev pip install "pytest>=8" "pytest-cov>=6"
micromamba run -n tinymapper-dev bash tests/build_indexes.sh 4
micromamba run -n tinymapper-dev python -m pytest tests/test_integration.py -v --no-cov
```

## Layout

```text
src/tinymapper/                the package: cli.py, the runner, the report
src/tinymapper/modes/          one module per mode: the commands a run runs
src/tinymapper/templates/      the report's page, which extends the report kit's
src/tinymapper/_report/        chromokit's report kit: never edited (chromokit sync replaces it)
tests/                       pytest; tests/ holds the test data
tests/report/                the report's test data: seven runs' files and their reports
env/                         the conda environment, and its lock
archive/                     the bash script of tinymapper 0.14.5 and before: not used
docs/                        the site's pages; docs/cli.md is the command line's reference
```

## Rules

- **A pull request is reviewed as a whole, and tested at its head**: the
  maintainer squash-merges it. A review says how the whole change affects the
  package: its behaviour, outputs, command line, Python API and docs. This
  applies to the brief given to an independent reviewer too.
- **A change a user can notice carries its changelog entry**, under
  `## Unreleased` in `docs/changelog.md`.
- **Every commit is a Conventional Commit:** `type(scope): summary`, and a body
  that says why.
- **Coverage stays at 80 %**, overall and on the lines a pull request changes:
  `uv run diff-cover coverage.xml --compare-branch=origin/master --fail-under=80`.
- **The command line is tested in-process**, with click's `CliRunner`; a
  subprocess is for third-party programs only.
- **Diagnostics go through logging** (`logging.getLogger("tinymapper")`),
  never `print`.
- **Nothing a user calls is renamed** (commands, options, output files,
  modules): an alias is added instead.
- **chromokit's files are never edited**: `overrides/`,
  `docs/stylesheets/chromokit.css`, `docs/javascripts/chromokit.js` and
  `src/tinymapper/_report/`, which `chromokit.json` lists and `npx
  github:js2264/chromokit check` verifies. The template's files take their
  changes from `uvx copier update`.
- **The options keep tinyMapper.sh's names** (`--keepIntermediate`,
  `--MNaseSizes`, `-v` for `--version`): scripts and autotinymapper call them.
- **The files MultiQC reads carry the sample's name**, not the run's hash:
  samtools' statistics and STAR's summary in `stats/<sample>/`, the `# name =`
  line of MACS3's `_peaks.xls`, hicstuff's report in `matrices/<sample>/`
  (docs/formats.md, "Statistics").
- **The unit tests run no program:** they check the commands a run would run.
  A test that runs one is an integration test, in `tests/test_integration.py`,
  and skips itself when the program is missing.

## Procedures

- **Adding a command:** its code, its tests (in-process), its section in
  `docs/cli.md` (`tests/test_docs.py` fails without it), and its changelog
  entry.
- **Adding an option:** its row in `docs/cli.md`, with its default; an option
  that changes a run's commands is tested in the mode's unit tests.
- **Changing the report:** write `tests/report/expected/` again and review its
  difference (`tests/report/README.md`); `report.txt` keeps its keys, which
  scripts read.
- **The test data:** no file over 5 MB in git (the pre-commit hook refuses
  it). The test genomes' indexes are built by `tests/build_indexes.sh`, never
  committed; the RNA-seq tests need STAR's index, which they do not build.
- **Changing a program's version:** `env/tinymapper.yaml`, then the lock
  (docs/contributing.md, "The conda environment"), then the integration tests.
- **Reviewing a pull request:** as a whole, against these rules; run the tests
  at its head, and the integration tests when a mode's commands changed.
