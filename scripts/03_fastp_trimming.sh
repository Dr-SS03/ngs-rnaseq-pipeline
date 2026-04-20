#!/usr/bin/env bash
# =============================================================================
# 03_fastp_trimming.sh
# Trim adapters and low-quality bases using fastp.
# Also runs FastQC on trimmed outputs for comparison.
#
# fastp auto-detects Illumina adapter sequences — no need to specify manually.
# =============================================================================
set -euo pipefail

source "$(dirname "$0")/../config/config.sh"

log "=== Step 3: fastp — Adapter Trimming & Quality Filtering ==="

if ! command -v fastp &>/dev/null; then
    echo "ERROR: fastp not found. Install with: conda install -c bioconda fastp"
    exit 1
fi

PASS=0
FAIL=0

for SRR in "${SAMPLES[@]}"; do
    R1_RAW="${FASTQ_DIR}/${SRR}_1.fastq.gz"
    R2_RAW="${FASTQ_DIR}/${SRR}_2.fastq.gz"
    R1_TRIM="${TRIMMED_DIR}/${SRR}_1_trimmed.fastq.gz"
    R2_TRIM="${TRIMMED_DIR}/${SRR}_2_trimmed.fastq.gz"
    FASTP_HTML="${QC_DIR}/fastp/${SRR}_fastp.html"
    FASTP_JSON="${QC_DIR}/fastp/${SRR}_fastp.json"

    if [[ ! -f "$R1_RAW" || ! -f "$R2_RAW" ]]; then
        log "  WARNING: FASTQ not found for ${SRR}. Skipping."
        (( FAIL++ ))
        continue
    fi

    log "--- Trimming ${SRR} ---"

    fastp \
        --in1  "${R1_RAW}"  \
        --in2  "${R2_RAW}"  \
        --out1 "${R1_TRIM}" \
        --out2 "${R2_TRIM}" \
        \
        --html "${FASTP_HTML}" \
        --json "${FASTP_JSON}" \
        \
        --thread "${THREADS}"           \
        --length_required "${MIN_LENGTH}" \
        --qualified_quality_phred "${QUAL_CUTOFF}" \
        --low_complexity_filter         \
        --complexity_threshold 30       \
        --detect_adapter_for_pe         \
        --correction                    \
        --overrepresentation_analysis   \
        \
        2>&1 | tee "${LOGS_DIR}/fastp/${SRR}_fastp.log"

    # Quick sanity check: ensure trimmed files are non-empty
    if [[ ! -s "${R1_TRIM}" ]]; then
        log "  ERROR: Trimmed file empty for ${SRR}. Check fastp log."
        (( FAIL++ ))
        continue
    fi

    log "  ${SRR}: Trimming complete → ${R1_TRIM}"
    (( PASS++ ))
done

# Run FastQC on trimmed reads to confirm improvement
log "--- Running FastQC on trimmed reads ---"
fastqc \
    --outdir "${QC_DIR}/fastqc_trimmed" \
    --threads "${THREADS}" \
    --quiet \
    "${TRIMMED_DIR}"/*.fastq.gz \
    2>&1 | tee "${LOGS_DIR}/fastqc/fastqc_trimmed.log"

log "=== Trimming complete: ${PASS} passed, ${FAIL} failed ==="
log "  Trimmed FASTQs : ${TRIMMED_DIR}/"
log "  fastp reports  : ${QC_DIR}/fastp/"
log "  FastQC trimmed : ${QC_DIR}/fastqc_trimmed/"
log "Next step: bash scripts/04_star_genome_index.sh"
