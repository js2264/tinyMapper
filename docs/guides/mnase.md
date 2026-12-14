# MNase-seq

`tinymapper -m MNase` maps an MNase-seq sample, keeps the fragments of a
nucleosome's size, makes tracks of the nucleosomes' coverage and positions,
and calls the nucleosomes.

## A run

```bash
tinymapper -m MNase -s ~/reads/JS001 -g ~/genomes/W303/W303 -o ~/results \
    --MNaseSizes 70,250
```

`--MNaseSizes` is the window of fragment sizes kept for the nucleosome
tracks, in bp, both included: 130 to 200 by default.

## What it does

1. **Mapping:** bwa-mem2 maps the pairs to the genome.
2. **Filtering:** samtools removes the duplicates and keeps the reads
   `--filter` keeps.
3. **Fragment sizes:** the fragments in the `--MNaseSizes` window, from its
   smallest to its largest size, both included, are kept in a BAM of their
   own, and their central 40 bp in another: both mates of each fragment, at
   the same 40 bp, from `int((size - 40) / 2)` bp after its start.
4. **Tracks:** deepTools' `bamCoverage` makes three tracks of the fragments in
   the window, in counts per million mapped reads (CPM):
    - their coverage;
    - the nucleosomes' positions (`--MNase`): the 2 central bases of each
      fragment of an even size, the 3 of an odd one, counted once, from the
      forward mate of its pair, then averaged over 10 bp (`--smoothLength
      10`);
    - the fragments centred (`--centerReads`): for each read, a window of the
      **read's length** centred on its fragment's centre, as deepTools 3.5
      and 4.1 count it. Its width is thus that of the reads, 50 bp for reads
      of 50 bp, 150 for reads of 150: the coverage of the nucleosomes
      themselves is the first track.
5. **Nucleosomes:** [hicstuff](https://koszullab.github.io/hicstuff/cli/#nucleosomes)'s
   `hicstuff nucleosomes` calls the nucleosomes of the fragments in the
   window, and writes their positions: the dyad of each fragment, its
   centre, spread over 40 bp, in counts per million dyads. A nucleosome is a
   peak of the dyads, smoothed with a Gaussian of 15 bp, at least 100 bp from
   a higher one; each has its scores, to filter on: its signal, its
   prominence, the ratio of its centre to its flanks and its fuzziness. It
   needs hicstuff 4.3.0 or newer.

## What it writes

In `--output`, for a sample `JS001` and `--MNaseSizes 70,250`
([File names](../formats.md#file-names)):

- `bam/genome/JS001/`: the filtered BAM, `…^filtered^70-250^<hash>.bam`, the
  fragments of the window, and `…^filtered^40bp^<hash>.bam`;
- `tracks/JS001/`: `….70-250.CPM.bw`, `….nucpos.CPM.bw` and
  `….nuccov.CPM.bw`; the nucleosomes called, `…^filtered^70-250^<hash>.nucleosomes.bed`,
  and their positions, `….nucleosome_positions.CPM.bw`
  ([Nucleosomes](../formats.md#nucleosomes));
- `stats/JS001/`: the statistics;
- `JS001.report.txt`, `.report_mqc.yaml`, `.report.html`: the report, with
  the sections `[reads]` and `[fragments]`, the fragments' sizes and the share
  in the window ([The report of a run](../formats.md#the-report-of-a-run)).

## Single-end reads

The size of a single-end read's fragment is unknown: the run makes a single
CPM track, extended to `--extend-reads`, without the window, the nucleosome
tracks nor the calls.
