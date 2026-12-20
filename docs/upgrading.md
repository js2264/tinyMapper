# Upgrading

What to change when you upgrade, by release. The [changelog](changelog.md)
lists every change.

## Unreleased

### hicstuff 4.4.0, for `--umi` in Hi-C and Micro-C

A Hi-C or Micro-C run with `--umi` has hicstuff remove the duplicate pairs by
UMI (`hicstuff pipeline --umi`), which needs hicstuff 4.4.0 or newer; with an
older one, it stops before it starts. Make the conda environment again from
the new lock, which installs hicstuff 4.4.0 ([Installation](installation.md)).

### hicstuff finds the restriction enzymes of a Hi-C run

Without `--restriction`, a Hi-C run gives hicstuff no `--enzyme`, and hicstuff
infers the enzymes from the reads, where tinymapper gave it `HpaII,HinfI`
(`DpnII,HinfI` before 0.14.21). It needs hicstuff 4.2.0 or newer, which the
conda environment holds; with an older one, such a run stops before it
starts. To map as before, give the enzymes: `--restriction HpaII,HinfI`. When
no enzyme stands out in the reads, hicstuff stops a run that filters its
pairs, the default, and asks for them: give them with `--restriction`
([Restriction enzymes](guides/hic.md#restriction-enzymes)).

### hicstuff 4.3.0, for MNase-seq and Micro-C

A paired-end MNase-seq run calls its nucleosomes with `hicstuff nucleosomes`,
and a Micro-C run (`-m MicroC`, or `-m HiC --restriction mnase`) has hicstuff
shift its map and write its nucleosomes: both need hicstuff 4.3.0 or newer,
and stop before they start with an older one. Make the conda environment
again from the new lock, which installs hicstuff 4.3.0
([Installation](installation.md)).

### The MNase-seq window includes its bounds

`--MNaseSizes 130,200` keeps the fragments from 130 to 200 bp, both included,
where it kept 131 to 199: the size-filtered BAM, its three tracks and the
report's `in_window_pct` gain the fragments of 130 and 200 bp. Give
`--MNaseSizes 131,199` to keep the fragments as before.

### A Micro-C run with your own `--hicstuff`

hicstuff refuses `--filter` with `--enzyme mnase`: drop `--filter` (or `-f`)
from a `--hicstuff` of yours for a Micro-C run, which otherwise stops before
it starts. The default `--hicstuff` leaves it out by itself.

## To 0.15.0

### Hi-C maps with bwa, by default

A Hi-C run maps with hicstuff's mapping mode 5spm, `bwa mem -5SPM`, instead
of its iterative mapping with bowtie2. It needs hicstuff 4.1.0 or newer:

- **In the environment of the conda lock,** nothing to do: it holds hicstuff
  4.1.0. Make it again from the new lock ([Installation](installation.md)).
- **With another hicstuff,** a Hi-C run stops before it starts, saying which
  version it found. Upgrade hicstuff, or map with bowtie2 as before:

    ```bash
    tinymapper -m HiC … --hicstuff '--mapping iterative --duplicates --filter --plot --no-cleanup'
    ```

The genome's bwa index, `bwa index <genome>.fa`, saves hicstuff making a
temporary one at each run; bowtie2's index is needed only to map with
bowtie2. The contact maps change with the aligner: compare a sample mapped
both ways before you mix maps of the two in one analysis.

### The log has a new name

`logs/<YYMMDD>-<sample>_<hash>.log` becomes
`logs/<sample>.tinymapper_<YYYYMMDDHHMMSS>.log`, and the `.err` file follows.
A script that finds a run's log by its hash reads the hash from the log's
header instead, the `## hash:` line ([Logs](formats.md#logs)); a glob on
`logs/*.log` still finds the logs.

### Statistics move to `stats/<sample>/`

STAR's summary of an RNA-seq run,
`bam/genome/<sample>/<sample>^mapped_<genome>^<hash>.bam.Log.final.out`, is now
`stats/<sample>/<sample>.Log.final.out`, beside samtools' statistics
([Statistics](formats.md#statistics)). MultiQC finds them where they are.

### For developers

conda-lock is no longer installed with tinymapper, and the `dev` extra is a
dependency group: `uv sync` installs the development tools
([Contributing](contributing.md)).
