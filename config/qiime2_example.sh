# Settings for 01_qiime2/run_qiime2.sh  -  EXAMPLE DATA
# For your own study: copy this file, change the values, and run
#   bash 01_qiime2/run_qiime2.sh config/my_study.sh

LAYOUT=paired                        # paired = R1 + R2 files | single = one file per sample (e.g. already merged reads)
MANIFEST=example/manifest.tsv        # made by hand or with 01_qiime2/make_manifest.sh
METADATA=example/metadata.tsv        # first column = sample-id
OUT=results/example/qiime2
THREADS=2

# --- Primers. Set both to "" if your company already removed them.
PRIMER_F=CCTAYGGGRBGCASCAG           # 341F  (V3-V4)
PRIMER_R=GGACTACNNGGGTATCTAAT        # 806R

# --- DADA2. Look at demux.qzv first (https://view.qiime2.org), then choose.
# Paired reads must still overlap by >= 12 bp: TRUNC_F + TRUNC_R >= insert length + 12
# (V3-V4 without primers is about 400-430 bp).
TRIM_F=0;  TRUNC_F=230
TRIM_R=0;  TRUNC_R=220
MAXEE_F=2; MAXEE_R=2
# For LAYOUT=single only TRIM_F, TRUNC_F and MAXEE_F are used.

# --- Taxonomy: EITHER a ready classifier (.qza) OR reference sequences + taxonomy to train one.
CLASSIFIER=""                        # e.g. databases/silva-138-99-nb-classifier.qza
REF_SEQS=example/reference/example_ref_seqs.fasta.gz     # small demo reference, not for real studies
REF_TAX=example/reference/example_ref_taxonomy.tsv

# --- Diversity: 0 = use the smallest sample that has at least MIN_DEPTH reads
SAMPLING_DEPTH=0
MIN_DEPTH=1000
