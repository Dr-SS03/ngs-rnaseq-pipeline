#!/usr/bin/env bash
# =============================================================================
# 02_fastqc.sh
# Run FastQC on raw FASTQ files to assess read quality before trimming.
# Generates per-sample HTML reports and ZIP archives.
# =============================================================================
set -euo pipefail

source "$(dirname "$0")/../config/config.sh"

log "=== Step 2: FastQC — Raw Read Quality Assessment ==="

if ! command -v fastqc &>/dev/null; then
    echo "ERROR: fastqc not found. Install with: conda install -c bioconda fastqc"
    exit 1
fi

PASS=0
FAIL=0

for SRR in "${SAMPLES[@]}"; do
    R1="${FASTQ_DIR}/${SRR}_1.fastq.gz"
    R2="${FASTQ_DIR}/${SRR}_2.fastq.gz"

    # Validate input files exist
    if [[ ! -f "$R1" || ! -f "$R2" ]]; then
        log "  WARNING: FASTQ files not found for ${SRR}. Skipping."
        (( FAIL++ ))
        continue
    fi

    log "--- Running FastQC on ${SRR} ---"

    fastqc \
        --outdir "${QC_DIR}/fastqc_raw" \
        --threads "${THREADS}" \
        --quiet \
        "${R1}" "${R2}" \
        2>&1 | tee "${LOGS_DIR}/fastqc/${SRR}_fastqc.log"

    log "  ${SRR}: FastQC complete"
    (( PASS++ ))
done

log "=== FastQC complete: ${PASS} passed, ${FAIL} failed ==="
log "  Reports: ${QC_DIR}/fastqc_raw/"
log "  TIP: Run MultiQC after all steps to aggregate all reports."
log "Next step: bash scripts/03_fastp_trimming.sh"
