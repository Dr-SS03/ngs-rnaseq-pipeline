#!/usr/bin/env bash
# =============================================================================
# 07_multiqc.sh
# Aggregate all QC metrics into a single interactive MultiQC HTML report.
# Searches the entire project directory for recognized QC output files.
# =============================================================================
set -euo pipefail

source "$(dirname "$0")/../config/config.sh"

log "=== Step 7: MultiQC — Aggregated QC Report ==="

if ! command -v multiqc &>/dev/null; then
    echo "ERROR: multiqc not found. Install with: pip install multiqc or conda install -c bioconda multiqc"
    exit 1
fi

MULTIQC_OUT="${QC_DIR}/multiqc"
mkdir -p "${MULTIQC_OUT}"

multiqc \
    "${BASE_DIR}"                              \
    --outdir    "${MULTIQC_OUT}"               \
    --filename  "multiqc_report_GSE52778"      \
    --title     "GSE52778 — Himes et al. 2014 RNA-seq QC" \
    --comment   "Human Airway Smooth Muscle Cells | Untreated vs Dexamethasone | GRCh38 / GENCODE v38" \
    --cl-config "sp: {star: {fn: '*_Log.final.out'}}" \
    --force                                    \
    2>&1 | tee "${LOGS_DIR}/multiqc.log"

log "=== MultiQC complete ==="
log "  Report: ${MULTIQC_OUT}/multiqc_report_GSE52778.html"
log ""
log "========================================================"
log "  PIPELINE COMPLETE"
log "========================================================"
log "  Count matrix (input for DESeq2):"
log "    ${COUNTS_DIR}/all_samples_counts_clean.txt"
log ""
log "  Next: Run the companion DESeq2 analysis:"
log "    https://github.com/Dr-SS03/bulk-rnaseq-deseq2-analysis"
log "========================================================"
