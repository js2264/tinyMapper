# Why tinymapper?

tinymapper maps and processes ChIP-seq (with or without an input and a
spike-in), RNA-seq, ATAC-seq, MNase-seq, Hi-C, Micro-C and shotgun reads, one sample
at a time, with one command: from the FASTQ files to filtered BAM files,
tracks, peaks or contact maps, with a log and a report.

## What it is for

- **One command per sample,** with the same options in every mode, which a
  cluster's job runs as it is ([Slurm](guides/slurm.md)).
- **Defaults that suit small genomes,** yeasts' first: the effective genome
  size, the filters, the tracks' normalisation.
- **Outputs that do not collide:** every file carries its run's hash, and many
  samples, and many runs of one, can share an output directory.
- **A record of each run:** its options and every command it ran, in its log;
  its numbers in its report, which MultiQC gathers over samples.

It runs the usual programs, bwa-mem2, STAR, samtools, deepTools, MACS3 and
hicstuff, and implements no alignment nor peak calling of its own.

## What it is not

- **The best, or the only, way to process these data.** Its choices are a
  lab's habits, written down: read what each mode does before you use it, and
  feedback is welcome.
- **A quality control of the reads.** Run FastQC on them first, at least.
- **A workflow manager.** It does not resume a run that failed, nor run many
  samples at once. For large projects, or genomes, a workflow such as
  [nf-core](https://nf-co.re)'s `chipseq`, `rnaseq`, `atacseq` or `hic`
  pipelines does both.
