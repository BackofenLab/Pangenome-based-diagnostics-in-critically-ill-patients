# Full Minigraph-Cactus GBZ files and matching reference FASTAs.
CHM13_GBZ="/data/graphs/mypg_CHM13.full.gbz"
GRCH38_GBZ="/data/graphs/mypg_GRCh38.full.gbz"
CHM13_REF="/data/references/hs1.fa"
GRCH38_REF="/data/references/hg38.fa"
RESULTS="/data/results/pangenome_graph_qc"

# Optional reuse of primary GFAs. Supply both files or neither.
CHM13_EXISTING_GFA=""
GRCH38_EXISTING_GFA=""

# Optional graph-path extraction inputs for chromosome completeness.
CHM13_OG=""
GRCH38_OG=""

# Optional reuse of CIGAR-bearing PAFs and corresponding path maps.
CHM13_PAF=""
CHM13_PATH_MAP=""
GRCH38_PAF=""
GRCH38_PATH_MAP=""

# Completeness alignment settings (identical for both references).
THREADS=40
ODGI_THREADS=8
MIN_MAPQ=5
MIN_ALN_BP=1000
DENOMINATOR=full

# Optional TSV: sample_id, chromosome, haplotype (non-applicable combinations).
NA_ROWS=""
