#!/usr/bin/env bash
# =============================================================================
# 00_setup_directories.sh
# Create all output directories required by the pipeline.
# Run this FIRST before any other script.
# =============================================================================
set -euo pipefail

source "$(dirname "$0")/../config/config.sh"

log "=== Setting up pipeline directory structure ==="

dirs=(
    "${RAW_DIR}"
    "${FASTQ_DIR}"
    "${TRIMMED_DIR}"
    "${ALIGNED_DIR}"
    "${COUNTS_DIR}"
    "${QC_DIR}/fastqc_raw"
    "${QC_DIR}/fastqc_trimmed"
    "${QC_DIR}/fastp"
    "${LOGS_DIR}/sra"
    "${LOGS_DIR}/fastqc"
    "${LOGS_DIR}/fastp"
    "${LOGS_DIR}/star"
    "${LOGS_DIR}/featurecounts"
    "${REF_DIR}/GRCh38"
    "${STAR_INDEX}"
)

for d in "${dirs[@]}"; do
    mkdir -p "$d"
    log "  Created: $d"
done

log "=== Directory setup complete ==="
log "Next step: bash scripts/01_download_sra.sh"
