#!/usr/bin/env bash
# =============================================================================
# 06_featurecounts.sh
# Quantify gene-level read counts from BAM files using featureCounts (Subread).
#
# Generates a single count matrix: all_samples_counts.txt (genes × samples)
# This matrix is the direct input for DESeq2 differential expression analysis.
# =============================================================================
set -euo pipefail

source "$(dirname "$0")/../config/config.sh"

log "=== Step 6: featureCounts — Gene-Level Quantification ==="

if ! command -v featureCounts &>/dev/null; then
    echo "ERROR: featureCounts not found. Install with: conda install -c bioconda subread"
    exit 1
fi

# Collect all sorted BAM files
BAM_FILES=()
for SRR in "${SAMPLES[@]}"; do
    BAM="${ALIGNED_DIR}/${SRR}_Aligned.sortedByCoord.out.bam"
    if [[ -f "${BAM}" ]]; then
        BAM_FILES+=("${BAM}")
    else
        log "  WARNING: BAM not found for ${SRR}: ${BAM}"
    fi
done

if [[ ${#BAM_FILES[@]} -eq 0 ]]; then
    echo "ERROR: No BAM files found. Run 05_star_alignment.sh first."
    exit 1
fi

log "  Quantifying ${#BAM_FILES[@]} BAM files..."
log "  GTF: ${GTF_FILE}"
log "  Strandedness: ${STRANDEDNESS} (0=unstranded, 1=stranded, 2=reverse)"

# ─────────────────────────────────────────────
# Run featureCounts
# -p : paired-end mode
# -B : require both ends mapped
# -C : exclude chimeric fragments
# -s : strand-specificity (set in config.sh)
# -T : threads
# -t : feature type (exon)
# -g : attribute in GTF to group features (gene_id)
# --fracOverlap : minimum overlap fraction
# ─────────────────────────────────────────────
COUNT_FILE="${COUNTS_DIR}/all_samples_counts.txt"

featureCounts \
    -a  "${GTF_FILE}"    \
    -o  "${COUNT_FILE}"  \
    -T  "${THREADS}"     \
    -t  exon             \
    -g  gene_id          \
    -s  "${STRANDEDNESS}" \
    -p  --countReadPairs \
    -B                   \
    -C                   \
    --fracOverlap "${MIN_OVERLAP}" \
    --extraAttributes gene_name,gene_type \
    "${BAM_FILES[@]}"    \
    2>&1 | tee "${LOGS_DIR}/featurecounts/featurecounts.log"

# ─────────────────────────────────────────────
# Post-processing: clean up column headers
# Replace full BAM paths with clean SRR IDs
# ─────────────────────────────────────────────
CLEAN_FILE="${COUNTS_DIR}/all_samples_counts_clean.txt"

# Keep header lines (starting with #), fix sample column names
head -n 2 "${COUNT_FILE}" | \
    sed 's|'"${ALIGNED_DIR}"'/||g' | \
    sed 's|_Aligned\.sortedByCoord\.out\.bam||g' \
    > "${CLEAN_FILE}"

# Append data lines
tail -n +3 "${COUNT_FILE}" >> "${CLEAN_FILE}"

log "  Clean count matrix: ${CLEAN_FILE}"

# Print assignment summary
log "=== featureCounts summary ==="
grep -E "Assigned|Unassigned" "${LOGS_DIR}/featurecounts/featurecounts.log" \
    | tee "${LOGS_DIR}/featurecounts/assignment_summary.txt"

log "  Count matrix  : ${COUNT_FILE}"
log "  Clean matrix  : ${CLEAN_FILE}"
log "  Summary stats : ${COUNTS_DIR}/all_samples_counts.txt.summary"
log "Next step: bash scripts/07_multiqc.sh"
log "Then run: Rscript R/count_matrix_qc.R"
