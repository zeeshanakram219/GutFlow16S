#!/usr/bin/env bash
# =====================================================================
#  QIIME 2: FASTQ -> ASV table, taxonomy, tree, diversity, files for R
#
#  Usage (from the main folder of this repository, QIIME 2 environment active):
#     bash 01_qiime2/run_qiime2.sh config/qiime2_example.sh
#
#  A step is skipped when its output already exists, so you can stop, look at a .qzv
#  file, change the settings and start again. To repeat a step, delete its output.
# =====================================================================
set -euo pipefail
[[ $# -eq 1 ]] || { echo "Usage: bash $0 <config file>"; exit 1; }
source "$1"
mkdir -p "$OUT/export"
say()  { printf '\n== %s\n' "$*"; }
todo() { [[ ! -e $1 ]] && say "$2"; }          # true when the output is missing

# ---- 1. Import -------------------------------------------------------------
if todo "$OUT/demux.qza" "1. Import FASTQ files"; then
  if [[ $LAYOUT == paired ]]; then
    TYPE='SampleData[PairedEndSequencesWithQuality]'; FMT=PairedEndFastqManifestPhred33V2
  else
    TYPE='SampleData[SequencesWithQuality]';          FMT=SingleEndFastqManifestPhred33V2
  fi
  qiime tools import --type "$TYPE" --input-path "$MANIFEST" --input-format $FMT --output-path "$OUT/demux.qza"
  qiime demux summarize --i-data "$OUT/demux.qza" --o-visualization "$OUT/demux.qzv"
fi
READS="$OUT/demux.qza"

# ---- 2. Remove primers -----------------------------------------------------
if [[ -n $PRIMER_F ]]; then
  READS="$OUT/demux-trimmed.qza"
  if todo "$READS" "2. Remove primers (cutadapt)"; then
    if [[ $LAYOUT == paired ]]; then
      qiime cutadapt trim-paired --i-demultiplexed-sequences "$OUT/demux.qza" \
        --p-front-f "$PRIMER_F" --p-front-r "$PRIMER_R" \
        --p-match-adapter-wildcards --p-discard-untrimmed --p-cores "$THREADS" \
        --o-trimmed-sequences "$READS"
    else
      # A merged read also ends with the reverse primer (as reverse complement): remove both ends
      R_RC=$(rev <<<"$PRIMER_R" | tr ACGTRYSWKMBDHVN TGCAYRSWMKVHDBN)
      qiime cutadapt trim-single --i-demultiplexed-sequences "$OUT/demux.qza" \
        --p-front "$PRIMER_F" --p-adapter "$R_RC" --p-times 2 --p-match-adapter-wildcards --p-discard-untrimmed \
        --p-cores "$THREADS" --o-trimmed-sequences "$READS"
    fi
    qiime demux summarize --i-data "$READS" --o-visualization "$OUT/demux-trimmed.qzv"
  fi
fi

# ---- 3. DADA2 --------------------------------------------------------------
if todo "$OUT/dada2" "3. DADA2: filter, denoise, merge, remove chimeras"; then
  if [[ $LAYOUT == paired ]]; then
    qiime dada2 denoise-paired --i-demultiplexed-seqs "$READS" \
      --p-trim-left-f $TRIM_F --p-trunc-len-f $TRUNC_F --p-max-ee-f $MAXEE_F \
      --p-trim-left-r $TRIM_R --p-trunc-len-r $TRUNC_R --p-max-ee-r $MAXEE_R \
      --p-n-threads "$THREADS" --output-dir "$OUT/dada2"
  else
    qiime dada2 denoise-single --i-demultiplexed-seqs "$READS" \
      --p-trim-left $TRIM_F --p-trunc-len $TRUNC_F --p-max-ee $MAXEE_F \
      --p-n-threads "$THREADS" --output-dir "$OUT/dada2"
  fi
  qiime metadata tabulate --m-input-file "$OUT/dada2/denoising_stats.qza" \
    --o-visualization "$OUT/dada2-stats.qzv"
fi

# ---- 4. Taxonomy -----------------------------------------------------------
if [[ -z $CLASSIFIER ]]; then
  CLASSIFIER="$OUT/classifier.qza"
  if todo "$CLASSIFIER" "4a. Train a classifier on the reference (primer region only)"; then
    if [[ $REF_SEQS == *.gz ]]; then gunzip -c "$REF_SEQS" > "$OUT/ref.fasta"; else cp "$REF_SEQS" "$OUT/ref.fasta"; fi
    qiime tools import --type 'FeatureData[Sequence]' --input-path "$OUT/ref.fasta" --output-path "$OUT/ref-seqs.qza"
    qiime tools import --type 'FeatureData[Taxonomy]' --input-path "$REF_TAX" --output-path "$OUT/ref-tax.qza"
    REF="$OUT/ref-seqs.qza"
    if [[ -n $PRIMER_F ]]; then
      qiime feature-classifier extract-reads --i-sequences "$REF" --p-f-primer "$PRIMER_F" --p-r-primer "$PRIMER_R" \
        --p-min-length 100 --p-max-length 600 --p-n-jobs "$THREADS" --o-reads "$OUT/ref-region.qza"
      REF="$OUT/ref-region.qza"
    fi
    qiime feature-classifier fit-classifier-naive-bayes --i-reference-reads "$REF" \
      --i-reference-taxonomy "$OUT/ref-tax.qza" --o-classifier "$CLASSIFIER"
    rm -f "$OUT/ref.fasta"
  fi
fi
if todo "$OUT/taxonomy.qza" "4b. Assign taxonomy"; then
  qiime feature-classifier classify-sklearn --i-classifier "$CLASSIFIER" \
    --i-reads "$OUT/dada2/representative_sequences.qza" --p-n-jobs "$THREADS" --o-classification "$OUT/taxonomy.qza"
fi

# ---- 5. Remove chloroplast and mitochondria ---------------------------------
if todo "$OUT/table.qza" "5. Remove chloroplast and mitochondria reads"; then
  qiime taxa filter-table --i-table "$OUT/dada2/table.qza" --i-taxonomy "$OUT/taxonomy.qza" \
    --p-exclude mitochondria,chloroplast --o-filtered-table "$OUT/table.qza"
  qiime taxa filter-seqs --i-sequences "$OUT/dada2/representative_sequences.qza" --i-taxonomy "$OUT/taxonomy.qza" \
    --p-exclude mitochondria,chloroplast --o-filtered-sequences "$OUT/rep-seqs.qza"
  qiime feature-table summarize --i-table "$OUT/table.qza" --m-sample-metadata-file "$METADATA" \
    --o-visualization "$OUT/table.qzv"
  qiime feature-table tabulate-seqs --i-data "$OUT/rep-seqs.qza" --o-visualization "$OUT/rep-seqs.qzv"
  qiime taxa barplot --i-table "$OUT/table.qza" --i-taxonomy "$OUT/taxonomy.qza" \
    --m-metadata-file "$METADATA" --o-visualization "$OUT/taxa-barplot.qzv"
fi

# ---- 6. Tree ---------------------------------------------------------------
if todo "$OUT/rooted-tree.qza" "6. Phylogenetic tree (MAFFT + FastTree)"; then
  qiime phylogeny align-to-tree-mafft-fasttree --i-sequences "$OUT/rep-seqs.qza" --p-n-threads "$THREADS" \
    --o-alignment "$OUT/aligned.qza" --o-masked-alignment "$OUT/aligned-masked.qza" \
    --o-tree "$OUT/unrooted-tree.qza" --o-rooted-tree "$OUT/rooted-tree.qza"
fi

# ---- 7. Export for R and PICRUSt2 -------------------------------------------
if todo "$OUT/export/feature-table.tsv" "7. Export files for R and PICRUSt2"; then
  for a in table rep-seqs taxonomy rooted-tree dada2/denoising_stats; do
    qiime tools export --input-path "$OUT/$a.qza" --output-path "$OUT/export"
  done
  mv "$OUT/export/dna-sequences.fasta" "$OUT/export/rep-seqs.fasta"
  mv "$OUT/export/stats.tsv" "$OUT/export/read-tracking.tsv"
  biom convert -i "$OUT/export/feature-table.biom" -o "$OUT/export/feature-table.tsv" --to-tsv
fi

# ---- 8. QIIME 2 diversity (quick look; the R analysis does this in more detail) --
if todo "$OUT/core-metrics" "8. Rarefaction curves and core diversity metrics"; then
  if [[ $SAMPLING_DEPTH -eq 0 ]]; then
    SAMPLING_DEPTH=$(awk -F'\t' -v m="$MIN_DEPTH" '
      /^#OTU/ {n=NF; next} /^#/ {next} {for (i=2;i<=n;i++) s[i]+=$i}
      END {d=0; for (i=2;i<=n;i++) if (s[i]>=m && (d==0 || s[i]<d)) d=s[i]; printf "%d", d}' "$OUT/export/feature-table.tsv")
    [[ $SAMPLING_DEPTH -gt 0 ]] || { echo "No sample has >= MIN_DEPTH ($MIN_DEPTH) reads"; exit 1; }
  fi
  echo "Sampling depth: $SAMPLING_DEPTH reads"
  qiime diversity alpha-rarefaction --i-table "$OUT/table.qza" --i-phylogeny "$OUT/rooted-tree.qza" \
    --p-max-depth "$SAMPLING_DEPTH" --m-metadata-file "$METADATA" --o-visualization "$OUT/alpha-rarefaction.qzv"
  qiime diversity core-metrics-phylogenetic --i-phylogeny "$OUT/rooted-tree.qza" --i-table "$OUT/table.qza" \
    --p-sampling-depth "$SAMPLING_DEPTH" --m-metadata-file "$METADATA" --output-dir "$OUT/core-metrics"
fi
say "Done. Files for R are in $OUT/export ; open the .qzv files at https://view.qiime2.org"
