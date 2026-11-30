#!/usr/bin/env bash
# Capture Hi-C (DpnII, hg38 HBB): merged BAM to pairtools to cooler + QC
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VENV="${ROOT}/.venv"
CHROMS="${ROOT}/reference/hg38.chrom.sizes"
CHR11_CHROMS="${ROOT}/reference/chr11.hg38.chrom.sizes"
CAPTURE_BED="${CAPTURE_BED:-${ROOT}/reference/HBB_capture_probes.bed}"
OUT="${ROOT}/output"
THREADS="${THREADS:-8}"
BIN_SIZE="${BIN_SIZE:-5000}"
CAPTURE_BIN_SIZE="${CAPTURE_BIN_SIZE:-1000}"
REGION="${REGION:-chr11:5122798-5382150}"
LOG="${OUT}/pairtools_run.log"

export DYLD_LIBRARY_PATH="${VENV}/lib/python3.12/site-packages/pysam:${DYLD_LIBRARY_PATH:-}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${OUT}/.mplconfig}"
export PATH="${ROOT}/bin:${PATH}"

source "${VENV}/bin/activate"
mkdir -p "${OUT}" "${MPLCONFIGDIR}"
exec >> "${LOG}" 2>&1

BAM="${1:-${ROOT}/CaptureHIC_Tristan_1.bam}"
SAMPLE="$(basename "${BAM}" .bwa.bam)"
SAMPLE="$(basename "${SAMPLE}" .bam)"

SORTED="${OUT}/${SAMPLE}.sorted.pairs.gz"
NODUPS="${OUT}/${SAMPLE}.nodups.pairs.gz"
CAPTURE="${OUT}/${SAMPLE}.capture.pairs.gz"
CAPTURE_CHR11="${OUT}/${SAMPLE}.capture_chr11.pairs.gz"
GENOME_COOL="${OUT}/${SAMPLE}.genome.${BIN_SIZE}bp.cool"
CAPTURE_COOL="${OUT}/${SAMPLE}.capture_chr11.${CAPTURE_BIN_SIZE}bp.cool"

echo "========================================"
echo "pairtools pipeline — $(date)"
echo "Sample:      ${SAMPLE}"
echo "BAM:         ${BAM}"
echo "Threads:     ${THREADS}"
echo "========================================"

[[ -f "${CAPTURE_BED}" ]] || { echo "Missing ${CAPTURE_BED}"; exit 1; }
[[ -f "${BAM}" ]] || { echo "Missing ${BAM}"; exit 1; }

if [[ ! -f "${BAM}.bai" ]]; then
  echo "=== Indexing BAM (optional, for QC) ==="
  samtools index -@ "${THREADS}" "${BAM}" &
  INDEX_PID=$!
fi

echo "=== Step 1/5: parse → sort ==="
pairtools parse \
  -c "${CHROMS}" \
  --nproc-in "${THREADS}" \
  --nproc-out "${THREADS}" \
  --drop-sam \
  "${BAM}" \
| pairtools sort --nproc "${THREADS}" -o "${SORTED}"

echo "=== Step 2/5: dedup ==="
pairtools dedup \
  --nproc-in "${THREADS}" \
  --nproc-out "${THREADS}" \
  --output-stats "${OUT}/${SAMPLE}.dedup.stats.txt" \
  --output "${NODUPS}" \
  --output-dups "${OUT}/${SAMPLE}.dups.pairs.gz" \
  --output-unmapped "${OUT}/${SAMPLE}.unmapped.pairs.gz" \
  "${SORTED}"

echo "=== Step 3/5: capture filter ==="
python3 "${ROOT}/scripts/filter_capture_pairs.py" \
  "${NODUPS}" "${CAPTURE_BED}" -o "${CAPTURE}"

echo "=== Step 4/5: genome ${BIN_SIZE}bp cool ==="
cooler cload pairs \
  -c1 2 -p1 3 -c2 4 -p2 5 \
  "${CHROMS}:${BIN_SIZE}" \
  "${NODUPS}" \
  "${GENOME_COOL}"
cooler balance "${GENOME_COOL}" || echo "WARN: genome balance did not fully converge"

echo "=== Step 5/5: HBB chr11 ${CAPTURE_BIN_SIZE}bp cool ==="
pairtools select 'chrom1=="chr11" and chrom2=="chr11"' \
  "${CAPTURE}" -o "${CAPTURE_CHR11}"
cooler cload pairs \
  -c1 2 -p1 3 -c2 4 -p2 5 \
  "${CHR11_CHROMS}:${CAPTURE_BIN_SIZE}" \
  "${CAPTURE_CHR11}" \
  "${CAPTURE_COOL}"
cooler balance "${CAPTURE_COOL}" || echo "WARN: capture balance did not fully converge"

echo "=== QC ==="
if [[ -n "${INDEX_PID:-}" ]]; then
  wait "${INDEX_PID}" || echo "WARN: BAM index failed or skipped"
fi
pairtools stats "${NODUPS}" -o "${OUT}/${SAMPLE}.hic_qc_pairtools.stats.txt"
python3 "${ROOT}/scripts/hic_pairs_qc.py" \
  "${CAPTURE}" "${CAPTURE_BED}" \
  -o "${OUT}/${SAMPLE}.hic_qc_metrics.json"

python3 "${ROOT}/scripts/plot_capture_qc.py" \
  --metrics-json "${OUT}/${SAMPLE}.hic_qc_metrics.json" \
  --bam-total "$(samtools view -c "${BAM}")" \
  --bam-mapped "$(samtools view -c -F 4 "${BAM}")" \
  --bam-on-bait "$(samtools view -c -L "${CAPTURE_BED}" "${BAM}")" \
  --bam-chr11 "$(samtools view -c "${BAM}" chr11)" \
  -o "${OUT}/${SAMPLE}.qc_capture_hic.png" \
  --title "${SAMPLE} — BWA -SP capture Hi-C QC"

python3 "${ROOT}/scripts/plot_hbb_contact_map.py" \
  "${CAPTURE_COOL}" --region "${REGION}" \
  -o "${OUT}/${SAMPLE}.HBB_contact_map.png"

echo "Done — $(date)"
