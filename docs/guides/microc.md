# Micro-C

`tinymapper -m MicroC` runs [hicstuff](https://github.com/koszullab/hicstuff)'s
pipeline on a Micro-C sample, a Hi-C library digested with micrococcal
nuclease (MNase): from the reads to the contact maps, at the resolution of
nucleosomes, with the tracks and calls of its nucleosomes.

## A run

```bash
tinymapper -m MicroC \
    -s ~/reads/MP275 \
    -g ~/genomes/S288c/S288c \
    -o ~/results \
    --binning 100
```

It is a [Hi-C](hic.md) run whose restriction is `mnase`, and takes the same
options; `--restriction` takes no other, nor does `--hicstuff` (`--enzyme`,
`-e`). hicstuff always runs with `--enzyme mnase`: it does not infer the
enzymes from the reads, as it does for a Hi-C run without `--restriction`.

## What it does

1. **hicstuff pipeline** runs with `--enzyme mnase`, which cuts the genome
   into chunks of 100 bp, and `--hicstuff`, by default
   `--mapping 5spm --duplicates --plot --no-cleanup`: the Hi-C default
   without `--filter`, which removes the uncuts and loops of restriction
   fragments, and which hicstuff refuses with MNase. A `--hicstuff` of yours
   that gives `--filter` stops the run before it starts.
2. In mapping mode `5spm`, the pairs record the 5' end of each mate, an MNase
   cut at the border of its nucleosome. hicstuff moves each mate 73 bp along
   its strand, onto the dyad of its nucleosome, as it builds the contact map,
   and writes the tracks and calls of the nucleosomes from the same dyads
   ([hicstuff's Micro-C guide](https://koszullab.github.io/hicstuff/guides/micro-c/)).
   tinymapper passes no shift: hicstuff's default is that of the map and of
   the tracks alike. To have hicstuff measure the shift on the library
   instead, from the strand cross-correlation of the 5' ends, pass it:

    ```bash
    tinymapper -m MicroC -s ~/reads/MP275 -g ~/genomes/S288c/S288c \
        --hicstuff '--mapping 5spm --duplicates --plot --no-cleanup --nucleosome-shift auto'
    ```

3. Then, as a Hi-C run: the distance law, hicstuff's report under the
   sample's name, the coverage track and, with juicer_tools on the `PATH`, a
   `.hic` map.

It needs hicstuff 4.3.0 or newer, which the conda environment holds; with an
older one, the run stops before it starts.

## What it writes

What a [Hi-C run writes](hic.md#what-it-writes), its orientation maps
included: in `matrices/MP275/`, `….same_strand.mcool` (`++` and `--` pairs),
`….inward.mcool` (`+-`) and `….outward.mcool` (`-+`), shifted as the contact
map is, so that together they add up to it, but unbalanced. And in
`tracks/MP275/`, the nucleosomes ([Nucleosomes](../formats.md#nucleosomes)):

- `…^<hash>.nucleosomes.bed`: the nucleosomes called, 3 bp at each dyad,
  with their scores;
- `…^<hash>.nucleosome_positions.CPM.bw`: each dyad spread over 40 bp;
- `…^<hash>.nucleosome_coverage.CPM.bw`: the 147 bp each nucleosome
  protects.

hicstuff's log, at the root of `--output`, gives the shift
(`Nucleosome shift: 73 bp (default for -e mnase -m 5spm).`) and what it
called (`Nucleosomes: … dyads, … called (… per kb, spacing … bp), h = 73 bp`).
hicstuff's report measures the library's nucleosomes in its section `mnase`:
its repeat length, and the excess of inward pairs that undigested spans of
nucleosomes leave.

## Paired-end reads only

A Micro-C run needs pairs: without an R2, it stops before it starts.
