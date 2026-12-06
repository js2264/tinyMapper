#!/usr/bin/env bash
# The indexes of the test genomes, built beside their FASTA files: bwa-mem2's
# (ChIP-seq, ATAC-seq, MNase-seq, shotgun) and bowtie2's (Hi-C mapped with
# bowtie2: --hicstuff '--mapping iterative ...'). Git keeps the FASTA files
# only: the indexes, 180 MB, are built from them (CONVENTIONS.md § 13). Hi-C's
# default mapping, 5spm, needs no index: hicstuff builds bwa's for the run.
#
# Usage: bash tests/build_indexes.sh [THREADS]. An index that is complete is
# kept; one with a file missing is built again. The integration tests run it.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
threads="${1:-2}"

complete() {
  # complete PREFIX SUFFIX...: whether every PREFIX<SUFFIX> is a file
  local prefix=$1 suffix
  shift
  for suffix in "$@"; do
    [ -f "$prefix$suffix" ] || return 1
  done
}

for genome in R64-1-1 CBS138; do
  prefix="$here/$genome/$genome"
  if ! complete "$prefix.fa" .0123 .amb .ann .bwt.2bit.64 .pac; then
    echo "bwa-mem2 index of $genome"
    bwa-mem2 index "$prefix.fa" > /dev/null 2>&1
  fi
  if ! complete "$prefix" .1.bt2 .2.bt2 .3.bt2 .4.bt2 .rev.1.bt2 .rev.2.bt2; then
    echo "bowtie2 index of $genome"
    bowtie2-build --quiet --threads "$threads" "$prefix.fa" "$prefix"
  fi
done
