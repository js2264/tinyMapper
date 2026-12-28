# Changelog

Every change a user can notice, by version, in
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/)'s format. Versions
follow [semantic versioning](https://semver.org). The releases before 0.15.0
came without notes: their sections are summed up from the history.

## Unreleased

### Added

- `--umi` tells the duplicates by UMI, for libraries whose read names end
  with one: `@<read>_<UMI>`, as umi_tools extract and autobcl2fastq write it,
  or `@<read>:<UMI>`, the 8th field of an Illumina name, as BCL Convert writes
  it, dual UMIs joined by `+`. Reads at the same coordinates, and for pairs
  with the same mate, are duplicates only if they carry the same UMI: every
  `samtools markdup` of a run reads it (`--barcode-rgx`), and the duplicates
  are removed or flagged as without `--umi`, in every mode. macs3 then keeps
  every read left (`--keep-dup all`), from copies of single-end BAMs without
  their flagged duplicates. A Hi-C or Micro-C run gives `--umi` to hicstuff
  pipeline, which needs hicstuff 4.4.0 or newer: an older one stops the run
  before it starts. The run checks that the first read of each FASTQ file,
  the input's too, carries a UMI (before any `/` for RNA-seq, where STAR cuts
  read names), and stops before it maps anything otherwise; so does a run
  whose samtools is older than 1.16, whose `markdup` has no `--barcode-rgx`
  (the conda environment installs 1.24). Refused with
  `--duplicates`. The log's header has `umi`, and the report's section `run`
  the key `umi` ([UMIs](concepts.md#umis)).

### Changed

- **The conda environment is locked again** (`env/conda-lock.yml`): it
  installs hicstuff 4.4.0, from PyPI, as bioconda does not have it yet, whose
  pipeline removes PCR duplicates by UMI, where it installed 4.3.0; and
  tinymapper 0.15.2, where it installed 0.15.1. The programs keep their
  versions ([Installation](installation.md#the-programs)).

## [0.16.0] - 2026-12-16 [YANKED]

Published by mistake, and yanked from PyPI. 0.15.2 has its changes.

## [0.15.2] - 2026-12-16

### Breaking changes

- **A Hi-C run without `--restriction` has hicstuff infer the restriction
  enzymes from the reads,** where tinymapper gave it `HpaII,HinfI`:
  `hicstuff pipeline` runs without `--enzyme`, which needs hicstuff 4.2.0 or
  newer, and with an older one such a run stops before it starts. When no
  enzyme stands out in the reads, hicstuff stops a run that filters its pairs,
  the default, and the run says to give them with `--restriction`.
  `--restriction HpaII,HinfI` maps as before
  ([Restriction enzymes](guides/hic.md#restriction-enzymes)). 0.14.21 had
  changed the default from `DpnII,HinfI` to `HpaII,HinfI` without saying so
  ([abd5c9a](https://github.com/js2264/tinyMapper/commit/abd5c9a)).
  ([#13](https://github.com/js2264/tinyMapper/pull/13))
- **A paired-end MNase-seq run calls its nucleosomes with hicstuff, which it
  needs, 4.3.0 or newer,** as do Micro-C runs: the conda environment installs
  hicstuff 4.3.0. With an older hicstuff, or none, such a run stops before it
  starts, and says why ([Upgrading](upgrading.md)).
  ([#12](https://github.com/js2264/tinyMapper/pull/12))

### Added

- **The log names the programs a run runs, with their paths and versions,**
  after its first records, as `tinyMapper.sh` did before 0.14.21:
  `samtools: /…/bin/samtools (version 1.21)`. A dry run names their paths
  alone ([Logs](formats.md#logs)).
  ([#13](https://github.com/js2264/tinyMapper/pull/13))
- **The report of a Hi-C run names the enzymes hicstuff cut the genome
  with,** `enzyme` in its section `hicstuff`, and on its page: those of
  `--restriction`, or those hicstuff inferred from the reads. The section
  `run` has `restriction` `NA` when it was left out.
  ([#13](https://github.com/js2264/tinyMapper/pull/13))
- **`-m MicroC`, for Micro-C libraries:** a Hi-C run whose restriction is
  `mnase`, which runs `hicstuff pipeline --enzyme mnase` with `--hicstuff`'s
  default but `--filter`, which hicstuff refuses with MNase. hicstuff shifts
  its map to the dyads of its nucleosomes, 73 bp from the 5' end of each
  mate, its own default, which tinymapper does not pass; `--hicstuff '…
  --nucleosome-shift auto'` measures the shift on the library instead.
  `--restriction` takes `mnase` alone with it, and so does `--hicstuff`'s own
  `--enzyme` ([Micro-C](guides/microc.md)).
  ([#12](https://github.com/js2264/tinyMapper/pull/12),
  [#13](https://github.com/js2264/tinyMapper/pull/13))
- **The nucleosomes of an MNase-seq run,** called by `hicstuff nucleosomes`
  on the fragments of `--MNaseSizes`, after the three tracks:
  `tracks/<sample>/…^filtered^<min>-<max>^<hash>.nucleosomes.bed`, BED6+4,
  3 bp at each dyad, with its scores, and `….nucleosome_positions.CPM.bw`,
  each fragment's centre spread over 40 bp
  ([Nucleosomes](formats.md#nucleosomes)).
  ([#12](https://github.com/js2264/tinyMapper/pull/12))
- **The orientation maps of a Hi-C or Micro-C run,** which hicstuff 4.3.0
  writes beside its contact map, go to `matrices/<sample>/` with it:
  `…^<hash>.same_strand.mcool` (`++` and `--` pairs), `….inward.mcool` (`+-`)
  and `….outward.mcool` (`-+`), at its resolutions, unbalanced, of the pairs
  before `--filter`; a Micro-C run's are shifted as its map is.
  ([#12](https://github.com/js2264/tinyMapper/pull/12))
- **The nucleosomes of a Micro-C run** (`-m MicroC`, or `-m HiC --restriction
  mnase`), which hicstuff writes, go to `tracks/<sample>/`:
  `…^<hash>.nucleosomes.bed`, `.nucleosome_positions.CPM.bw` and
  `.nucleosome_coverage.CPM.bw`.
  ([#12](https://github.com/js2264/tinyMapper/pull/12))

### Changed

- **The fragments of `--MNaseSizes` are kept from its smallest to its largest
  size, both included,** as the documentation said, and as deepTools'
  `bamCoverage --MNase` and `hicstuff nucleosomes` keep them: from 130 to
  200 bp by default, where 131 to 199 were. The tracks of a run gain the
  fragments of these two sizes.
  ([#12](https://github.com/js2264/tinyMapper/pull/12))
- **A Hi-C run with a restriction that cuts at no site** (`mnase`, `dnase`, in
  any case, or a chunk size) runs hicstuff without `--filter` when
  `--hicstuff` is the default, and says so in its log: hicstuff 4.3.0 refuses
  to filter the uncuts and loops of restriction fragments that such a
  restriction does not make. A `--hicstuff` of yours that gives `--filter`
  (or `-f`) with one stops the run before it starts, with hicstuff's reason.
  ([#12](https://github.com/js2264/tinyMapper/pull/12))
- **The conda environment is locked again** (`env/conda-lock.yml`). hicstuff
  4.3.0 comes from PyPI, as bioconda does not have it yet, and its
  dependencies from conda; the lock installs tinymapper 0.15.1, where it
  installed 0.14.25; and it moves to Python 3.13, deepTools 4.0.0 and MACS3
  3.1.0 ([Installation](installation.md#the-programs)).
  ([#12](https://github.com/js2264/tinyMapper/pull/12))

### Fixed

- **The 40 bp BAM of an MNase-seq run,** `…^filtered^40bp^<hash>.bam`, holds
  the central 40 bp of each fragment, for both its mates: from the
  fragment's start, the position of the mate whose template length is
  positive, `int((size - 40) / 2)` bp further, `40M`, the mate at the same
  position, a template length of ±40, without bases nor tags. Each record
  kept its own alignment, moved by half the fragment less 40 from its own
  position, which put the reverse mates beyond their fragment.
  ([#12](https://github.com/js2264/tinyMapper/pull/12))
- **A Hi-C run given `-D`, hicstuff's short `--duplicates`, in `--hicstuff`**
  finds its pairs without duplicates, for the distance law and the outputs;
  `-d`, hicstuff's `--distance-law`, was taken for `--duplicates`. The options
  are read word by word.
  ([#12](https://github.com/js2264/tinyMapper/pull/12))
- **The documentation says what `.nuccov.CPM.bw` holds:** for each read, a
  window of the read's length centred on its fragment's centre, as deepTools'
  `--centerReads` counts it, 50 bp for reads of 50 bp and 150 for reads of
  150.
  ([#12](https://github.com/js2264/tinyMapper/pull/12))

## [0.15.1] - 2026-12-06

### Fixed

- **tinymapper accepts older pydantic, PyYAML and rich-click again:** it
  asks for `pydantic>=2.0`, `pyyaml>=6.0` and `rich-click>=1.8.6`, the
  oldest its tests pass with. 0.15.0 asked for their newest releases,
  `pydantic>=2.14.4`, `pyyaml>=6.0.4` and `rich-click>=1.9.9`, which an
  automated update of its dependencies had raised its requirements to.
  Installed by pip in the conda environment, it put a second copy of them
  over conda's, and conda-forge has no PyYAML 6.0.4 to package it with.
  ([#10](https://github.com/js2264/tinyMapper/pull/10))

## [0.15.0] - 2026-12-06

### Breaking changes

- **Hi-C maps with hicstuff's mapping mode 5spm, `bwa mem -5SPM`, by
  default,** instead of its iterative mapping with bowtie2: `--hicstuff`'s
  default is `--mapping 5spm --duplicates --filter --plot --no-cleanup`. It
  needs hicstuff 4.1.0 or newer, which the conda environment holds; with an
  older one, a run stops before it starts, and says so. bwa's index of the
  genome is used if it is there, and hicstuff makes a temporary one
  otherwise. To map as before, pass
  `--hicstuff '--mapping iterative --duplicates --filter --plot --no-cleanup'`
  ([Upgrading](upgrading.md)).
  ([#5](https://github.com/js2264/tinyMapper/pull/5))

### Added

- **The report of a run:** at its end, a run writes `<sample>.report.txt`,
  every number of the run, `<sample>.report_mqc.yaml`, its row of MultiQC's
  General Statistics table, and `<sample>.report.html`, a page to read it
  with, in its output directory: the reads, mapped, kept and duplicated; the
  spike-in calibration; the peaks and the fraction of reads in them; the
  fragments' sizes; the strands; hicstuff's numbers
  ([The report of a run](formats.md#the-report-of-a-run)).
  ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **`tinymapper-report`,** a second command, writes the report again from a
  run's output directory ([Command line](cli.md#tinymapper-report)).
  ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **The statistics of a run, under the sample's name,** in `stats/<sample>/`:
  samtools' flagstat, stats and markdup, and the reads in peaks or on each
  strand. MultiQC's samtools module reads them, and names their row after the
  sample ([Statistics](formats.md#statistics)).
  ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **A Hi-C run writes hicstuff's report** under the sample's name, in
  `matrices/<sample>/`, so that hicstuff's MultiQC row is the sample's (it
  needs hicstuff 4.1.0 or newer).
  ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **A documentation site,** <https://js2264.github.io/tinyMapper/>, with a
  guide per mode, the command line and the files a run writes; it takes over
  the README's sections. ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **`CITATION.cff`,** for GitHub's *Cite this repository*.
  ([#5](https://github.com/js2264/tinyMapper/pull/5))

### Changed

- **The log is named after the sample and the second the run started:**
  `logs/<sample>.tinymapper_<YYYYMMDDHHMMSS>.log` instead of
  `logs/<YYMMDD>-<sample>_<hash>.log`, and the `.err` file takes the same
  name. The run's hash moves into the log's header, which follows hicstuff's:
  `## key: value` lines (the version, the date, the command line, the hash,
  then every option), then `---`. The last line says what the run wrote and
  how long it took. A glob on `logs/*.log` still finds the logs
  ([Logs](formats.md#logs)). ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **STAR's summary of an RNA-seq run** moves from
  `bam/genome/<sample>/<sample>^mapped_<genome>^<hash>.bam.Log.final.out` to
  `stats/<sample>/<sample>.Log.final.out`, so that MultiQC's STAR module names
  its row after the sample. ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **MACS3's `_peaks.xls`** carries the sample's name on its `# name =` line,
  which MultiQC's MACS2 module names its row after; the file keeps its name.
  ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **The conda environment,** `env/conda-lock.yml`, holds hicstuff 4.1.0
  (3.2.5 before), on Python 3.10, and the release of tinymapper it is locked
  for, locked again at each release.
  ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **The bash script of tinymapper 0.14.5 and before,** `tinyMapper.sh` at the
  repository's root, moves to `archive/`. The `tinyMapper.sh` the package
  installs, which runs `tinymapper`, is unchanged.
  ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **The package's license** is declared by its SPDX expression,
  `GPL-3.0-or-later`. ([#5](https://github.com/js2264/tinyMapper/pull/5))

### Removed

- **conda-lock is no longer installed with tinymapper,** which never imported
  it: it is a development tool, in the `dev` dependency group.
  ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **The `dev` extra:** it is a dependency group, which `uv sync` installs.
  `pip install tinymapper[dev]` warns, and installs tinymapper alone.
  ([#5](https://github.com/js2264/tinyMapper/pull/5))

### Fixed

- **With hicstuff 4, a Hi-C run left its `.cool` matrix** at the root of the
  output directory: it goes to `matrices/<sample>/`, as with hicstuff 3.
  ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **Hi-C runs of one output directory shared hicstuff's temporary files,** in
  `tmp/`: each run has its own folder, `tmp/<sample>^<hash>/`, which it
  removes at its end. ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **The tracks work with deepTools 4.0,** which removed `--ignoreDuplicates`:
  they leave out the reads flagged as duplicates (`--samFlagExclude 1024`),
  and the duplicates of single-end and RNA-seq reads are flagged, not
  removed. ([#4](https://github.com/js2264/tinyMapper/pull/4))
- **Single-end runs extend their reads** to `--extend-reads` in `bamCompare`
  (ChIP-seq with an input) and in the stranded RNA-seq tracks, which failed
  with a bare `--extendReads`. ([#4](https://github.com/js2264/tinyMapper/pull/4))
- **Runs that share an output directory** make each folder before they write
  in it. ([60f4d3f](https://github.com/js2264/tinyMapper/commit/60f4d3f))
- **`--balance` sets how the Hi-C contact maps are balanced:** its
  arguments go to `cooler balance`, which balances each resolution of the
  `.mcool`, as hicstuff's `--balancing-args`. No run used it before, in the
  bash script or the package. Its default,
  `--cis-only --min-nnz 3 --mad-max 7`, which no run applied, is now empty:
  the maps are balanced with `cooler balance`'s defaults, as they were.
  ([#5](https://github.com/js2264/tinyMapper/pull/5))
- **A calibrated ChIP-seq run removes the alignments of all its reads to the
  spike-in genome,** `bam/spikein/<sample>/<sample>^mapped_<spike-in>^<hash>.sam`
  and its input's, which it left: they are intermediate files, as large as
  the others it removes. `--keepIntermediate` keeps them.
  ([#5](https://github.com/js2264/tinyMapper/pull/5))

## [0.14.25] - 2026-05-19

### Added

- MultiQC in the conda environment.
  ([0a157d4](https://github.com/js2264/tinyMapper/commit/0a157d4))
- FASTQ files named `<prefix>_nvq_R1.fq.gz`, single-end.
  ([0bc85d2](https://github.com/js2264/tinyMapper/commit/0bc85d2))

### Fixed

- Hi-C runs keep hicstuff's intermediate files until tinymapper has moved
  them (`--no-cleanup`). ([0bc85d2](https://github.com/js2264/tinyMapper/commit/0bc85d2))
- The version of the archived bash script.
  ([0cbaf02](https://github.com/js2264/tinyMapper/commit/0cbaf02))

## [0.14.24] - 2026-05-12

### Added

- `--extend-reads`, the length to which the tracks extend single-end reads.
  ([35b8fc2](https://github.com/js2264/tinyMapper/commit/35b8fc2))
- The shotgun mode maps pairs as pairs; `--as-single-end` maps each read
  alone, as before. ([8679edc](https://github.com/js2264/tinyMapper/commit/8679edc))
- A ChIP-seq sample's log2 ratio to its input.
  ([ce44420](https://github.com/js2264/tinyMapper/commit/ce44420))
- Integration tests, with the programs of the conda environment.
  ([b5ad962](https://github.com/js2264/tinyMapper/commit/b5ad962))

### Changed

- Every mode but RNA-seq and Hi-C maps with bwa-mem2, instead of bowtie2.
  ([1bb230a](https://github.com/js2264/tinyMapper/commit/1bb230a))
- Peaks are called by MACS3, instead of MACS2.
  ([c9191c8](https://github.com/js2264/tinyMapper/commit/c9191c8))
- The conda environment is locked, in `env/conda-lock.yml`.
  ([f3c1fcc](https://github.com/js2264/tinyMapper/commit/f3c1fcc))

### Fixed

- ChIP-seq with a spike-in calibration.
  ([a59de03](https://github.com/js2264/tinyMapper/commit/a59de03))

## [0.14.23] - 2026-05-11

### Changed

- The sdist leaves out the test data.
  ([3cd160f](https://github.com/js2264/tinyMapper/commit/3cd160f))

## [0.14.22] - 2026-05-11

### Fixed

- `tinymapper --version` gives the package's version.
  ([576ee70](https://github.com/js2264/tinyMapper/commit/576ee70))

## [0.14.21] - 2026-05-11

Tagged, but neither released on GitHub nor published on PyPI.

### Changed

- **tinymapper is a Python package,** with the command `tinymapper`, which
  takes the bash script's options; the `tinyMapper.sh` it installs runs it.
  ([a06fee4](https://github.com/js2264/tinyMapper/commit/a06fee4))
- Single-end reads, in every mode but Hi-C.
  ([cffa321](https://github.com/js2264/tinyMapper/commit/cffa321))

### Added

- Hi-C runs compute the distance law (`hicstuff distancelaw`).
  ([4e9e57c](https://github.com/js2264/tinyMapper/commit/4e9e57c))
- MNase-seq runs keep the fragments' central 40 bp in a BAM file of their own,
  and `--gsize` sets MACS's effective genome size.
  ([#3](https://github.com/js2264/tinyMapper/pull/3))

### Fixed

- A command that fails stops the run, and `--duplicates` keeps the
  duplicates. ([#3](https://github.com/js2264/tinyMapper/pull/3))
- Hi-C runs moved files that hicstuff had not written.
  ([abd5c9a](https://github.com/js2264/tinyMapper/commit/abd5c9a))

## [0.14.5] - 2026-03-14

From 0.10.0, through 0.11.0, 0.12.0, 0.13.0 and 0.14.0, which were not
released.

### Added

- The shotgun mode. ([958e329](https://github.com/js2264/tinyMapper/commit/958e329))
- MNase-seq's track of the nucleosomes' coverage.
  ([a9cb043](https://github.com/js2264/tinyMapper/commit/a9cb043))
- FASTQ files named `<prefix>_nvq_R1.fq.gz`, `<prefix>…_S<n>_R1….gz` and
  `<prefix>.end1.gz`. ([908609f](https://github.com/js2264/tinyMapper/commit/908609f),
  [418e27a](https://github.com/js2264/tinyMapper/commit/418e27a),
  [1be83c1](https://github.com/js2264/tinyMapper/commit/1be83c1))

### Changed

- RNA-seq maps with STAR. ([c78bfbe](https://github.com/js2264/tinyMapper/commit/c78bfbe))
- Hi-C contact maps leave out the mitochondrial chromosome, and are made by
  `cooler cload` alone; hicstuff 3.2.4 or newer.
  ([75b3b23](https://github.com/js2264/tinyMapper/commit/75b3b23),
  [469c160](https://github.com/js2264/tinyMapper/commit/469c160),
  [cb8012a](https://github.com/js2264/tinyMapper/commit/cb8012a))
- The README installs the environment with micromamba.
  ([2c0dbc5](https://github.com/js2264/tinyMapper/commit/2c0dbc5))

### Fixed

- Hi-C runs move their contact maps and pairs to their folders, and remove
  their own temporary files only.
  ([647fcf4](https://github.com/js2264/tinyMapper/commit/647fcf4),
  [f460cc1](https://github.com/js2264/tinyMapper/commit/f460cc1),
  [94e5273](https://github.com/js2264/tinyMapper/commit/94e5273))
- A run that fails cleans up, and exits with an error.
  ([2987a5d](https://github.com/js2264/tinyMapper/commit/2987a5d),
  [38deaf7](https://github.com/js2264/tinyMapper/commit/38deaf7))

## [0.10.0] - 2022-01-21

The first release.
