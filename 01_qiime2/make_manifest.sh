#!/usr/bin/env bash
# Make a QIIME 2 manifest from a folder of FASTQ files.
#   bash 01_qiime2/make_manifest.sh <fastq_folder> paired|single > manifest.tsv
# Paired files must end in _R1/_R2 or _1/_2 (Illumina "_S1_L001_R1_001" also works).
# The sample ID is the part of the file name before that ending: check it matches metadata.tsv.
set -euo pipefail
dir=$(cd "$1" && pwd); layout=${2:-paired}
shopt -s nullglob
if [[ $layout == paired ]]; then
  printf 'sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n'
  for f in "$dir"/*_R1.f*q.gz "$dir"/*_R1_001.f*q.gz "$dir"/*_1.f*q.gz; do
    b=$(basename "$f")
    case $b in
      *_R1_001.*) r=${f/_R1_001./_R2_001.}; id=${b%_R1_001.*}; id=$(sed -E 's/_S[0-9]+(_L[0-9]+)?$//' <<<"$id");;
      *_R1.*)     r=${f/_R1./_R2.};         id=${b%_R1.*};;
      *)          r=${f/_1./_2.};           id=${b%_1.*};;
    esac
    [[ -f $r ]] || { echo "No R2 file for $f" >&2; exit 1; }
    printf '%s\t%s\t%s\n' "$id" "$f" "$r"
  done
else
  printf 'sample-id\tabsolute-filepath\n'
  for f in "$dir"/*.f*q.gz; do b=$(basename "$f"); printf '%s\t%s\n' "${b%%.*}" "$f"; done
fi
