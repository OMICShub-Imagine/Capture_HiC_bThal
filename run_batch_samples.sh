#!/usr/bin/env bash
# Run full BAM pipeline for multiple Capture Hi-C samples (sequential).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="${ROOT}/output"
THREADS="${THREADS:-8}"
SAMPLES=("$@")

if [[ ${#SAMPLES[@]} -eq 0 ]]; then
  SAMPLES=(CaptureHIC_Tristan_2 CaptureHIC_Tristan_3 CaptureHIC_Tristan_4)
fi

export DYLD_LIBRARY_PATH="${ROOT}/.venv/lib/python3.12/site-packages/pysam:${DYLD_LIBRARY_PATH:-}"
export MPLCONFIGDIR="${OUT}/.mplconfig"
export PATH="${ROOT}/bin:${PATH}"
export THREADS

mkdir -p "${OUT}" "${MPLCONFIGDIR}"

echo "Batch run — $(date)"
echo "Samples: ${SAMPLES[*]}"
echo

for SAMPLE in "${SAMPLES[@]}"; do
  BAM="${ROOT}/${SAMPLE}.bam"
  LOG="${OUT}/${SAMPLE}.pipeline.log"
  GENOTYPE="$(python3 "${ROOT}/scripts/lookup_genotype.py" "${SAMPLE}")"

  if [[ ! -f "${BAM}" ]]; then
    echo "SKIP ${SAMPLE}: missing ${BAM}" | tee -a "${OUT}/batch_run.log"
    continue
  fi

  if [[ -f "${OUT}/${SAMPLE}.bam_full.dedup.pairs.gz" && -f "${OUT}/${SAMPLE}.bam_full.hic_qc_metrics.json" ]]; then
    echo "SKIP ${SAMPLE}: outputs already exist (delete to rerun)" | tee -a "${OUT}/batch_run.log"
    continue
  fi

  rm -f "${OUT}/${SAMPLE}.bam_full.pairs.gz" "${OUT}/${SAMPLE}.pipeline.log"

  echo "=== Starting ${SAMPLE} (${GENOTYPE}) — $(date) ===" | tee -a "${OUT}/batch_run.log"
  export GENOTYPE LOG="${OUT}/${SAMPLE}.pipeline.log"
  bash "${ROOT}/run_full_bam.sh" "${BAM}"
  echo "=== Finished ${SAMPLE} — $(date) ===" | tee -a "${OUT}/batch_run.log"
done

python3 "${ROOT}/scripts/summarize_qc_batch.py" -o "${OUT}/capture_hic_qc_summary.tsv"

echo "Batch complete — $(date)"
