# Hi-C

`tinymapper -m HiC` runs [hicstuff](https://github.com/koszullab/hicstuff)'s
pipeline on a Hi-C sample, from the reads to the contact maps, and adds a
coverage track and the distance law.

## A run

```bash
tinymapper -m HiC \
    -s ~/reads/JS001 \
    -g ~/genomes/W303/W303 \
    -o ~/results \
    --binning 1000
```

`--binning` is the bin size of the contact map, in bp. hicstuff finds the
restriction enzymes the library was digested with in its reads;
`--restriction DpnII,HinfI` names them instead
([Restriction enzymes](#restriction-enzymes)).

## What it does

1. **hicstuff pipeline** maps the pairs, assigns them to restriction
   fragments, those of `--restriction`'s enzymes or of the enzymes it infers
   from the reads, filters them, removes their duplicates, and bins them into a
   contact map, at `--binning` and coarser resolutions (`.cool`, `.mcool`).
   `--hicstuff` passes it options
   (`--mapping 5spm --duplicates --filter --plot --no-cleanup` by default).
2. **hicstuff distancelaw** computes the contacts' decay with distance.
3. **hicstuff report** writes hicstuff's report of the run, under the sample's
   name ([hicstuff's report](../formats.md#hicstuffs-report)).
4. **The coverage track:** the mapped reads, without duplicates, in counts
   per million (CPM), by bedtools and bedGraphToBigWig.
5. A `.hic` contact map, by juicer_tools, when it is on the `PATH`.

With `--umi`, for a library whose read names end with a UMI, hicstuff
removes the duplicate pairs by UMI (`hicstuff pipeline --umi`, a hicstuff
newer than 4.3.0), and the coverage track's duplicates, reads at the same
position, are told by UMI too ([UMIs](../concepts.md#umis)).

### Mapping

Since 0.15.0, hicstuff maps in its mode 5spm, `bwa mem -5SPM`, which needs
hicstuff 4.1.0 or newer. bwa's index of the genome
(`bwa index ~/genomes/W303/W303.fa`) is used when it is beside the FASTA;
without it, hicstuff makes a temporary one at each run. To map with bowtie2,
as tinymapper did before 0.15.0, pass hicstuff's iterative mapping, which
needs bowtie2's index:

```bash
tinymapper -m HiC -s ~/reads/JS001 -g ~/genomes/W303/W303 \
    --hicstuff '--mapping iterative --duplicates --filter --plot --no-cleanup'
```

hicstuff's temporary files go to `tmp/<sample>^<hash>/`, a folder of the
run's own, which the run removes at its end.

### Restriction enzymes { #restriction-enzymes }

Without `--restriction`, tinymapper gives hicstuff no `--enzyme`: hicstuff
infers the enzymes of the library from its first million read pairs, from
their ligation junctions (`GATCGATC` for DpnII) and the cut sites their reads
start at, and cuts the genome at their sites. Its log says which it found, and
so does the run's report, as `enzyme` in its section `hicstuff`
([The report of a run](../formats.md#the-report-of-a-run)). To know them
before a run:

```bash
hicstuff enzyme -F ~/reads/JS001_R1.fq.gz -R ~/reads/JS001_R2.fq.gz
```

When no enzyme stands out in the reads, hicstuff stops a run that filters its
pairs, as the default `--hicstuff` does (`--filter`), and the run says to give
the enzymes; a run that does not filter them has its genome cut into chunks of
5000 bp instead. `--restriction` gives the enzymes, which hicstuff then takes
as they are:

```bash
tinymapper -m HiC -s ~/reads/JS001 -g ~/genomes/W303/W303 --restriction DpnII,HinfI
```

Inferring them needs hicstuff 4.2.0 or newer: with an older one, a run without
`--restriction` stops before it starts. Until 0.15.1, tinymapper gave hicstuff
`HpaII,HinfI` by default, from 0.14.21, and `DpnII,HinfI` before.

### Micro-C

A Micro-C library, digested with MNase, has its own mode, `-m MicroC`, which
runs hicstuff with `--enzyme mnase` ([Micro-C](microc.md)). `-m HiC
--restriction mnase` runs the same. The default `--hicstuff` then leaves out
`--filter`, which hicstuff refuses with a restriction that cuts at no site
(`mnase`, `dnase`, or a chunk size such as `1000`); given in your own
`--hicstuff` with such a restriction, `--filter` stops the run before it
starts.

### Balancing

hicstuff balances each resolution of the `.mcool` with `cooler balance`,
with its defaults. `--balance` gives it other arguments, which hicstuff 4.1.0
checks before the run starts:

```bash
tinymapper -m HiC -s ~/reads/JS001 -g ~/genomes/W303/W303 \
    --balance '--cis-only --min-nnz 3 --mad-max 7'
```

## What it writes

In `--output`, for a sample `JS001` ([File names](../formats.md#file-names)):

- `matrices/JS001/`: the contact maps, `…^<hash>.cool` and `.mcool`; with
  hicstuff 4.3.0 or newer, its three orientation maps, `….same_strand.mcool`
  (`++` and `--` pairs), `….inward.mcool` (`+-`) and `….outward.mcool`
  (`-+`), at the same resolutions, unbalanced, of the pairs before `--filter`
  ([hicstuff's orientation maps](https://koszullab.github.io/hicstuff/formats/#orientation-maps));
  and hicstuff's report, `JS001.report.txt`, `.report_mqc.yaml` and
  `.report.html`;
- `pairs/JS001/`: the pairs kept, `…^<hash>.valid_idx_pcrfree.pairs.gz`, the
  fragments, `.frags.tsv`, and hicstuff's plots of the pairs;
- `plots/JS001/`: the distance law, `.distance_law.pdf` and `.tsv`, and the
  fragments' sizes;
- `bam/genome/JS001/`: the reads of each side, `….fwd.bam` and `….rev.bam`;
- `tracks/JS001/`: `….CPM.bw`;
- `JS001^<hash>.hicstuff_<YYYYMMDDHHMMSS>.log`: hicstuff's log;
- `JS001.report.txt`, `.report_mqc.yaml`, `.report.html`: tinymapper's report,
  with the sections `[reads]` and `[hicstuff]`, taken from hicstuff's report,
  to which its page links ([The report of a run](../formats.md#the-report-of-a-run)).

hicstuff names its outputs after the prefix tinymapper gives it,
`<sample>^<hash>`, which keeps two runs of a sample apart; its report is
written again under the sample's name alone, so that MultiQC's rows of
tinymapper and of hicstuff are the sample's. MultiQC's own hicstuff module
needs a line of configuration to name its row after the sample too
([MultiQC](../formats.md#report_mqcyaml)).

## Paired-end reads only

A Hi-C run needs pairs: without an R2, it stops before it starts.
