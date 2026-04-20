#!/usr/bin/env bash
# =============================================================================
# 05_star_alignment.sh
# Align trimmed paired-end reads to GRCh38 using STAR (2-pass mode).
#
# Strategy: 2-pass STAR alignment
#   Pass 1 (per-sample): Discover novel splice junctions
#   Pass 2 (all samples): Final alignment using combined junction database
#   This improves sensitivity for novel exon-exon junctions.
#
# Output per sample:
#   - Coordinate-sorted BAM
#   - BAM index (.bai)
#   - Alignment summary log
#   - Unmapped reads (for QC audit)
# =============================================================================
set -euo pipefail

source "$(dirname "$0")/../config/config.sh"

log "=== Step 5: STAR 2-Pass Alignment ==="

if ! command -v STAR &>/dev/null; then
    echo "ERROR: STAR not found. Install with: conda install -c bioconda star"
    exit 1
fi

# ─────────────────────────────────────────────
# PASS 1: per-sample alignment to collect SJ.out.tab
# ─────────────────────────────────────────────
log "--- Pass 1: Discovering splice junctions ---"
SJ_DIR="${LOGS_DIR}/star/pass1_junctions"
mkdir -p "${SJ_DIR}"

for SRR in "${SAMPLES[@]}"; do
    R1="${TRIMMED_DIR}/${SRR}_1_trimmed.fastq.gz"
    R2="${TRIMMED_DIR}/${SRR}_2_trimmed.fastq.gz"

    if [[ ! -f "$R1" || ! -f "$R2" ]]; then
        log "  WARNING: Trimmed FASTQ not found for ${SRR}. Skipping pass 1."
        continue
    fi

    log "  Pass 1: ${SRR}"
    PASS1_DIR="${SJ_DIR}/${SRR}"
    mkdir -p "${PASS1_DIR}"

    STAR \
        --runThreadN            "${THREADS}"        \
        --genomeDir             "${STAR_INDEX}"     \
        --readFilesIn           "${R1}" "${R2}"     \
        --readFilesCommand      zcat                \
        --outSAMtype            BAM Unsorted        \
        --outSAMmode            NoQS                \
        --runMode               alignReads          \
        --outFileNamePrefix     "${PASS1_DIR}/${SRR}_" \
        --alignSJoverhangMin    8                   \
        --alignSJDBoverhangMin  1                   \
        --outFilterMismatchNmax 999                 \
        --outFilterMismatchNoverReadLmax 0.04       \
        --alignIntronMin        20                  \
        --alignIntronMax        1000000             \
        --alignMatesGapMax      1000000             \
        2>&1 | tee "${LOGS_DIR}/star/${SRR}_pass1.log"
done

# Collect all novel SJ files
SJ_FILES=( "${SJ_DIR}"/*/*_SJ.out.tab )
log "  Collected ${#SJ_FILES[@]} splice junction files."

# ─────────────────────────────────────────────
# PASS 2: final alignment with augmented junction database
# ─────────────────────────────────────────────
log "--- Pass 2: Final alignment with augmented splice junctions ---"

PASS=0
FAIL=0

for SRR in "${SAMPLES[@]}"; do
    R1="${TRIMMED_DIR}/${SRR}_1_trimmed.fastq.gz"
    R2="${TRIMMED_DIR}/${SRR}_2_trimmed.fastq.gz"

    if [[ ! -f "$R1" || ! -f "$R2" ]]; then
        log "  WARNING: Trimmed FASTQ not found for ${SRR}. Skipping pass 2."
        (( FAIL++ ))
        continue
    fi

    OUT_PREFIX="${ALIGNED_DIR}/${SRR}_"

    log "  Aligning ${SRR}..."

    STAR \
        --runThreadN                "${THREADS}"           \
        --genomeDir                 "${STAR_INDEX}"        \
        --readFilesIn               "${R1}" "${R2}"        \
        --readFilesCommand          zcat                   \
        --outFileNamePrefix         "${OUT_PREFIX}"        \
        \
        --sjdbFileChrStartEnd       "${SJ_FILES[@]}"       \
        --sjdbOverhang              99                     \
        \
        --outSAMtype                BAM SortedByCoordinate \
        --outSAMattributes          NH HI AS NM MD         \
        --outSAMstrandField         intronMotif            \
        --outSAMunmapped            Within                 \
        --outFilterType             BySJout                \
        --outFilterMultimapNmax     20                     \
        --outFilterMismatchNmax     999                    \
        --outFilterMismatchNoverReadLmax 0.04              \
        --alignSJoverhangMin        8                      \
        --alignSJDBoverhangMin      1                      \
        --alignIntronMin            20                     \
        --alignIntronMax            1000000                \
        --alignMatesGapMax          1000000                \
        --quantMode                 GeneCounts             \
        --limitBAMsortRAM           "${STAR_RAM}"          \
        2>&1 | tee "${LOGS_DIR}/star/${SRR}_pass2.log"

    # Index the sorted BAM
    BAM="${OUT_PREFIX}Aligned.sortedByCoord.out.bam"
    if [[ -f "${BAM}" ]]; then
        samtools index -@ "${THREADS}" "${BAM}"
        log "  ${SRR}: Alignment complete, BAM indexed."

        # Print flagstat summary
        samtools flagstat "${BAM}" \
            > "${LOGS_DIR}/star/${SRR}_flagstat.txt"
        log "  ${SRR}: flagstat → ${LOGS_DIR}/star/${SRR}_flagstat.txt"
        (( PASS++ ))
    else
        log "  ERROR: BAM not produced for ${SRR}."
        (( FAIL++ ))
    fi
done

log "=== STAR alignment complete: ${PASS} passed, ${FAIL} failed ==="
log "  BAM files : ${ALIGNED_DIR}/"
log "  Logs      : ${LOGS_DIR}/star/"
log "  TIP: Check *_Log.final.out for per-sample mapping rates."
log "Next step: bash scripts/06_featurecounts.sh"
