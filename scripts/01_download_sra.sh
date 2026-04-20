#!/usr/bin/env bash
# =============================================================================
# 01_download_sra.sh
# Download raw sequencing reads from NCBI SRA using prefetch + fasterq-dump.
#
# Dataset : SRP033351 (GSE52778) — Himes et al. 2014
# Samples : SRR1039508 – SRR1039515 (8 paired-end samples)
# =============================================================================
set -euo pipefail

source "$(dirname "$0")/../config/config.sh"

log "=== Step 1: Downloading raw reads from NCBI SRA ==="
log "Dataset: SRP033351 (GSE52778)"
log "Samples: ${#SAMPLES[@]}"

# Check that sra-tools is available
if ! command -v prefetch &>/dev/null; then
    echo "ERROR: sra-tools not found. Install with: conda install -c bioconda sra-tools"
    exit 1
fi

for SRR in "${SAMPLES[@]}"; do
    log "--- Prefetching ${SRR} ---"

    # prefetch downloads .sra file to RAW_DIR
    prefetch \
        --output-directory "${RAW_DIR}" \
        --progress \
        "${SRR}" \
        2>&1 | tee "${LOGS_DIR}/sra/${SRR}_prefetch.log"

    log "--- Converting ${SRR} to FASTQ ---"

    # fasterq-dump converts .sra → paired-end FASTQs
    # --split-files : R1 and R2 in separate files
    # --threads     : parallel conversion
    # --skip-technical : skip technical reads (barcodes etc.)
    fasterq-dump \
        --outdir "${FASTQ_DIR}" \
        --temp "${FASTQ_DIR}" \
        --threads "${THREADS}" \
        --split-files \
        --skip-technical \
        --progress \
        "${RAW_DIR}/${SRR}/${SRR}.sra" \
        2>&1 | tee "${LOGS_DIR}/sra/${SRR}_fasterqdump.log"

    # Compress FASTQs to save disk space
    log "  Compressing ${SRR} FASTQs with pigz..."
    pigz -p "${THREADS}" "${FASTQ_DIR}/${SRR}_1.fastq" "${FASTQ_DIR}/${SRR}_2.fastq"

    log "  ${SRR}: Download + conversion complete"
    log "  Files: ${FASTQ_DIR}/${SRR}_1.fastq.gz  |  ${FASTQ_DIR}/${SRR}_2.fastq.gz"
done

# Print summary of downloaded files
log "=== Download complete. File sizes: ==="
du -sh "${FASTQ_DIR}"/*.fastq.gz | tee "${LOGS_DIR}/sra/fastq_sizes.txt"
log "Next step: bash scripts/02_fastqc.sh"
