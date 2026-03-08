#!/bin/bash
# BcellExTRECT batch runner for HPC
# Usage: bash scripts/run_batch.sh <bam_list.txt> <output_dir> [threads]
#
# bam_list.txt: one BAM path per line
# output_dir: directory for all results
# threads: number of parallel jobs (default: 1)

set -euo pipefail

BAM_LIST="${1:?Usage: $0 <bam_list.txt> <output_dir> [threads]}"
OUT_DIR="${2:?Usage: $0 <bam_list.txt> <output_dir> [threads]}"
THREADS="${3:-1}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PIPELINE="${SCRIPT_DIR}/bcell_extect.py"

mkdir -p "${OUT_DIR}"

echo "BcellExTRECT batch run"
echo "  BAM list: ${BAM_LIST}"
echo "  Output:   ${OUT_DIR}"
echo "  Threads:  ${THREADS}"
echo "  Pipeline: ${PIPELINE}"
echo ""

# Check dependencies
command -v samtools >/dev/null 2>&1 || { echo "ERROR: samtools not found"; exit 1; }
command -v python3 >/dev/null 2>&1 || { echo "ERROR: python3 not found"; exit 1; }
python3 -c "import numpy" 2>/dev/null || { echo "ERROR: numpy not installed"; exit 1; }

run_sample() {
    local bam="$1"
    local out="$2"
    local sample
    sample=$(basename "${bam}" .bam)
    sample=$(basename "${sample}" .cram)

    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Processing ${sample}..."
    python3 "${PIPELINE}" \
        --bam "${bam}" \
        --out "${out}" \
        --sample "${sample}" \
        2>&1 | tee "${out}/${sample}.log"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Done: ${sample}"
}
export -f run_sample
export PIPELINE

if [ "${THREADS}" -eq 1 ]; then
    while IFS= read -r bam; do
        [ -z "${bam}" ] && continue
        [[ "${bam}" == \#* ]] && continue
        run_sample "${bam}" "${OUT_DIR}"
    done < "${BAM_LIST}"
else
    # Use GNU parallel if available, otherwise xargs
    if command -v parallel >/dev/null 2>&1; then
        cat "${BAM_LIST}" | grep -v '^#' | grep -v '^$' | \
            parallel -j "${THREADS}" run_sample {} "${OUT_DIR}"
    else
        cat "${BAM_LIST}" | grep -v '^#' | grep -v '^$' | \
            xargs -I {} -P "${THREADS}" bash -c "run_sample '{}' '${OUT_DIR}'"
    fi
fi

# Merge results
echo ""
echo "Merging results..."
MERGED="${OUT_DIR}/all_bcf_results.tsv"
first=true
for f in "${OUT_DIR}"/*_bcf.tsv; do
    [ -f "$f" ] || continue
    if $first; then
        cat "$f" > "${MERGED}"
        first=false
    else
        tail -n +2 "$f" >> "${MERGED}"
    fi
done

if [ -f "${MERGED}" ]; then
    echo "Merged results: ${MERGED}"
    echo ""
    cat "${MERGED}"
fi

echo ""
echo "Batch run complete."
