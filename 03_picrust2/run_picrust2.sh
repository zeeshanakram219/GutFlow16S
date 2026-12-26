#!/usr/bin/env bash
# Predict functions (MetaCyc pathways, EC and KO) from ASVs with PICRUSt2.
#   conda activate picrust2
#   bash 03_picrust2/run_picrust2.sh <folder with rep-seqs.fasta + feature-table> <output folder> [threads] [traits]
# Works with the export folder of 01_qiime2 and with the output of 02_dada2_R.
# traits: EC (default, enough for pathways, faster) or EC,KO (also KEGG orthologs).
# Memory: PICRUSt2 2.6 loads large tables. Use a computer or server with well above 8 GB (32 GB is comfortable).
set -euo pipefail
in=$1; out=$2; threads=${3:-2}; traits=${4:-EC}
table="$in/feature-table.biom"; [[ -f $table ]] || table="$in/feature-table-plain.tsv"
[[ ! -e "$out/full" ]] || { echo "$out/full already exists - delete it to run again"; exit 1; }
mkdir -p "$out"
picrust2_pipeline.py -s "$in/rep-seqs.fasta" -i "$table" -o "$out/full" -p "$threads" --in_traits "$traits"
add_descriptions.py -i "$out/full/pathways_out/path_abun_unstrat.tsv.gz" -m METACYC -o "$out/pathways.tsv"
for t in ${traits//,/ }; do
  add_descriptions.py -i "$out/full/${t}_metagenome_out/pred_metagenome_unstrat.tsv.gz" -m "$t" -o "$out/$t.tsv.gz"
done
# NSTI = distance to the closest reference genome. High values (> 1) mean uncertain predictions.
gunzip -c "$out/full/EC_metagenome_out/weighted_nsti.tsv.gz" > "$out/weighted_nsti.tsv"
echo "Done: $out/pathways.tsv is the input for the R analysis"
