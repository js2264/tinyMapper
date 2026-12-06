# The test data

Reads and genomes small enough for a run to take seconds, and the report's
test data. How the tests use them: the contributing page,
[docs/contributing.md](../docs/contributing.md).

- `test<Mode>_R1.fastq.gz` and `_R2.fastq.gz` (`testHiC_R1.fq.gz` and `_R2`):
  paired-end reads of each mode. `testChIP` (200,000 pairs) and
  `testChIP.input` (100,000) are a ChIP-seq sample and its input;
  `testChIP.IP` (100,000), which no test runs, is another ChIP-seq sample.
  `testATAC_se.fastq.gz` and `testShotgun_se.fq.gz` are single-end reads.
- `R64-1-1/R64-1-1.fa`, *S. cerevisiae*'s genome, which the runs map to, and
  `CBS138/CBS138.fa`, *C. glabrata*'s, the spike-in genome of the calibrated
  ChIP-seq run.
- `blacklist.bed`: regions the tracks leave out, for `--blacklist`.
- `report/`: what seven runs left, as much as their reports read, and their
  reports ([report/README.md](report/README.md)).

## The genomes' indexes

They are not in git: no file over 5 MB is (CONVENTIONS.md § 13). Build
bwa-mem2's and bowtie2's beside the FASTA files, with the programs of the
conda environment:

```bash
bash tests/build_indexes.sh 4
```

The RNA-seq run needs STAR's index of R64-1-1, in `R64-1-1/R64-1-1/STAR/`,
which the script does not build:

```bash
mkdir -p tests/R64-1-1/R64-1-1/STAR
STAR --runMode genomeGenerate --genomeSAindexNbases 10 --runThreadN 4 \
  --genomeDir tests/R64-1-1/R64-1-1/STAR --genomeFastaFiles tests/R64-1-1/R64-1-1.fa \
  --outFileNamePrefix tests/R64-1-1/R64-1-1/STAR/
```

## A run of each mode

`tests/test_integration.py` runs these, and more; by hand, from the
repository's root:

```bash
# ChIP-seq: alone, with an input, and calibrated on a spike-in genome
tinymapper -m ChIP -s tests/testChIP -g tests/R64-1-1/R64-1-1 -o results
tinymapper -m ChIP -s tests/testChIP -i tests/testChIP.input -g tests/R64-1-1/R64-1-1 -o results
tinymapper -m ChIP -s tests/testChIP -i tests/testChIP.input -g tests/R64-1-1/R64-1-1 -c tests/CBS138/CBS138 -o results

# ATAC-seq, paired-end and single-end
tinymapper -m ATAC -s tests/testATAC -g tests/R64-1-1/R64-1-1 -o results
tinymapper -m ATAC -s tests/testATAC_se -g tests/R64-1-1/R64-1-1 --extend-reads 500 -o results

# MNase-seq
tinymapper -m MNase -s tests/testMNase -g tests/R64-1-1/R64-1-1 --MNaseSizes 70,250 -o results

# RNA-seq, with STAR's index
tinymapper -m RNA -s tests/testRNA -g tests/R64-1-1/R64-1-1 -o results

# Hi-C
tinymapper -m HiC -s tests/testHiC -g tests/R64-1-1/R64-1-1 --binning 2000 --restriction DpnII,HinfI -o results

# Shotgun
tinymapper -m shotgun -s tests/testShotgun -g tests/R64-1-1/R64-1-1 -o results
```
