# tinymapper

[![PyPI](https://img.shields.io/pypi/v/tinymapper)](https://pypi.org/project/tinymapper/)
[![Python versions](https://img.shields.io/pypi/pyversions/tinymapper)](https://pypi.org/project/tinymapper/)
[![CI](https://github.com/js2264/tinyMapper/actions/workflows/ci.yml/badge.svg)](https://github.com/js2264/tinyMapper/actions/workflows/ci.yml)
[![Docs](https://github.com/js2264/tinyMapper/actions/workflows/docs.yml/badge.svg)](https://js2264.github.io/tinyMapper/)
[![Codecov](https://codecov.io/gh/js2264/tinyMapper/branch/master/graph/badge.svg)](https://codecov.io/gh/js2264/tinyMapper)
[![License](https://img.shields.io/pypi/l/tinymapper)](LICENSE)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)

Map and process ChIP-seq (with or without an input and a spike-in), RNA-seq,
ATAC-seq, MNase-seq, Hi-C, Micro-C and shotgun reads, one sample at a time: from the
FASTQ files to filtered BAM files, tracks, peaks or contact maps, with a log
and a report of each run. tinymapper runs bwa-mem2, STAR, samtools, deepTools,
MACS3 and [hicstuff](https://github.com/koszullab/hicstuff); it implements no
alignment nor peak calling of its own.

## Install

With every program it runs, in a [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html)
environment (Linux):

```bash
micromamba create -n tinymapper -f https://raw.githubusercontent.com/js2264/tinyMapper/refs/heads/master/env/conda-lock.yml -y
```

The package alone, when the programs are on your `PATH`:

```bash
pip install tinymapper
```

## Quick start

```bash
micromamba activate tinymapper
tinymapper -m ChIP -s ~/reads/JS001_IP -i ~/reads/JS001_input -g ~/genomes/R64-1-1/R64-1-1 -o ~/results
```

`--sample` and `--input` are path prefixes of the FASTQ files
(`~/reads/JS001_IP_R1.fq.gz` and `_R2.fq.gz`), `--genome` that of the genome,
indexed (`~/genomes/R64-1-1/R64-1-1.fa`). The run writes its outputs, its log
and its report, `JS001_IP.report.html`, in `~/results`.

## Documentation

<https://js2264.github.io/tinyMapper/>: [installation](https://js2264.github.io/tinyMapper/installation/),
[quick start](https://js2264.github.io/tinyMapper/quickstart/), a guide per
mode, [the command line](https://js2264.github.io/tinyMapper/cli/),
[the files a run writes](https://js2264.github.io/tinyMapper/formats/) and
[how to cite tinymapper](https://js2264.github.io/tinyMapper/citation/).

`tinyMapper.sh`, which the package installs, runs `tinymapper` with the same
options, for Slurm scripts and autotinymapper. The bash script of tinymapper
0.14.5 and before is kept in [`archive/`](archive/tinyMapper.sh).
