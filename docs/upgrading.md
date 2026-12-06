# Upgrading

What to change when you upgrade, by release. The [changelog](changelog.md)
lists every change.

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
