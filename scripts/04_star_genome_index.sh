#!/usr/bin/env bash
# =============================================================================
# 04_star_genome_index.sh
# Build STAR genome index for GRCh38 + GENCODE v38 annotation.
#
# NOTE: This step only needs to run ONCE per reference + annotation combination.
# Index generation requires ~32 GB RAM and takes ~45–60 minutes.
# Once built, the index is reused for all alignment jobs.
# =============================================================================
set -euo pipefail

source "$(dirname "$0")/../config/config.sh"

log "=== Step 4: Building STAR Genome Index ==="
log "  Genome : ${GENOME_FA}"
log "  GTF    : ${GTF_FILE}"
log "  Index  : ${STAR_INDEX}"
log "  Threads: ${THREADS}"

# Validate inputs
if [[ ! -f "${GENOME_FA}" ]]; then
    echo "ERROR: Genome FASTA not found: ${GENOME_FA}"
    echo "Download from: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/"
    exit 1
fi
if [[ ! -f "${GTF_FILE}" ]]; then
    echo "ERROR: GTF not found: ${GTF_FILE}"
    echo "Download from: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/"
    exit 1
fi

# Skip if index already exists (saves time on re-runs)
if [[ -f "${STAR_INDEX}/SA" ]]; then
    log "  STAR index already exists at ${STAR_INDEX}. Skipping."
    log "  Delete ${STAR_INDEX} to force re-indexing."
    exit 0
fi

STAR \
    --runMode           genomeGenerate      \
    --runThreadN        "${THREADS}"        \
    --genomeDir         "${STAR_INDEX}"     \
    --genomeFastaFiles  "${GENOME_FA}"      \
    --sjdbGTFfile       "${GTF_FILE}"       \
    --sjdbOverhang      99                  \
    --genomeSAindexNbases "${STAR_GENOME_SA_SPARSE}" \
    --limitGenomeGenerateRAM "${STAR_RAM}"  \
    2>&1 | tee "${LOGS_DIR}/star/genome_index.log"

log "=== STAR genome index complete ==="
log "  Index directory: ${STAR_INDEX}"
log "Next step: bash scripts/05_star_alignment.sh"
