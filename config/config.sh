#!/usr/bin/env bash
# =============================================================================
# config.sh — Central configuration for the NGS RNA-seq pipeline
#
# Dataset : Himes et al. 2014 (PLoS One)
# GEO     : GSE52778  |  SRA : SRP033351
# Organism: Homo sapiens (GRCh38 / GENCODE v38)
# Design  : Human Airway Smooth Muscle cells — untreated vs dexamethasone
# =============================================================================

# ─────────────────────────────────────────────
# BASE DIRECTORY — CHANGE THIS TO YOUR PATH
# ─────────────────────────────────────────────
export BASE_DIR="/path/to/ngs-rnaseq-pipeline"

# ─────────────────────────────────────────────
# DIRECTORY STRUCTURE
# ─────────────────────────────────────────────
export RAW_DIR="${BASE_DIR}/data/raw"         # SRA prefetch output
export FASTQ_DIR="${BASE_DIR}/data/fastq"     # fasterq-dump FASTQ output
export TRIMMED_DIR="${BASE_DIR}/data/trimmed" # fastp-trimmed FASTQs
export ALIGNED_DIR="${BASE_DIR}/data/aligned" # STAR BAM output
export COUNTS_DIR="${BASE_DIR}/data/counts"   # featureCounts output
export QC_DIR="${BASE_DIR}/qc"                # QC reports
export LOGS_DIR="${BASE_DIR}/logs"            # Pipeline logs
export REF_DIR="${BASE_DIR}/reference"        # Reference genome + annotation

# ─────────────────────────────────────────────
# REFERENCE FILES
# ─────────────────────────────────────────────
export GENOME_FA="${REF_DIR}/GRCh38/GRCh38.primary_assembly.genome.fa"
export GTF_FILE="${REF_DIR}/GRCh38/gencode.v38.annotation.gtf"
export STAR_INDEX="${REF_DIR}/STAR_index_GRCh38_v38"

# ─────────────────────────────────────────────
# TOOL PARAMETERS
# ─────────────────────────────────────────────
export THREADS=8                         # CPU threads per job
export STAR_RAM=32000000000              # Max RAM for STAR (32 GB)
export STAR_GENOME_SA_SPARSE=14          # genomeSAindexNbases (use 14 for GRCh38)
export MIN_MAPQ=255                      # Minimum MAPQ for uniquely mapped reads

# fastp trimming parameters
export MIN_LENGTH=20                     # Discard reads shorter than 20 bp
export QUAL_CUTOFF=20                    # Phred quality cutoff
export MIN_COMPLEXITY=0.3               # Low complexity filter (30%)

# featureCounts parameters
export STRANDEDNESS=0                    # 0=unstranded, 1=stranded, 2=reverse
                                         # (check with RSeQC infer_experiment.py)
export MIN_OVERLAP=1                     # Minimum overlap with feature

# ─────────────────────────────────────────────
# SAMPLE IDs (SRA accessions)
# ─────────────────────────────────────────────
export SAMPLES=(
    "SRR1039508"   # N61311  | untreated
    "SRR1039509"   # N61311  | dexamethasone
    "SRR1039510"   # N052611 | untreated
    "SRR1039511"   # N052611 | dexamethasone
    "SRR1039512"   # N080611 | untreated
    "SRR1039513"   # N080611 | dexamethasone
    "SRR1039514"   # N061011 | untreated
    "SRR1039515"   # N061011 | dexamethasone
)

# Sample metadata — cell line per SRR
declare -A CELL_LINE
CELL_LINE["SRR1039508"]="N61311"
CELL_LINE["SRR1039509"]="N61311"
CELL_LINE["SRR1039510"]="N052611"
CELL_LINE["SRR1039511"]="N052611"
CELL_LINE["SRR1039512"]="N080611"
CELL_LINE["SRR1039513"]="N080611"
CELL_LINE["SRR1039514"]="N061011"
CELL_LINE["SRR1039515"]="N061011"
export CELL_LINE

# Sample metadata — treatment per SRR
declare -A TREATMENT
TREATMENT["SRR1039508"]="untreated"
TREATMENT["SRR1039509"]="dexamethasone"
TREATMENT["SRR1039510"]="untreated"
TREATMENT["SRR1039511"]="dexamethasone"
TREATMENT["SRR1039512"]="untreated"
TREATMENT["SRR1039513"]="dexamethasone"
TREATMENT["SRR1039514"]="untreated"
TREATMENT["SRR1039515"]="dexamethasone"
export TREATMENT

# ─────────────────────────────────────────────
# LOGGING HELPER
# ─────────────────────────────────────────────
log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "${LOGS_DIR}/pipeline.log"
}
export -f log
