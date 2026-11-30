#!/usr/bin/env bash
# Resume full BAM run from step 2 (pairs already extracted)
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VENV="${ROOT}/.venv"
CHROMS="${ROOT}/reference/hg38.chrom.sizes"
CHR11_CHROMS="${ROOT}/reference/chr11.hg38.chrom.sizes"
CAPTURE_BED="${CAPTURE_BED:-${ROOT}/reference/HBB_capture_probes.bed}"
OUT="${ROOT}/output"
THREADS="${THREADS:-8}"
GENOME_BIN="${GENOME_BIN:-5000}"
CAPTURE_BIN="${CAPTURE_BIN:-1000}"
LOG="${OUT}/full_bam_run.log"

export DYLD_LIBRARY_PATH="${VENV}/lib/python3.12/site-packages/pysam:${DYLD_LIBRARY_PATH:-}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${OUT}/.mplconfig}"
export PATH="${ROOT}/bin:${PATH}"

source "${VENV}/bin/activate"
mkdir -p "${OUT}" "${MPLCONFIGDIR}"
exec >> "${LOG}" 2>&1

SAMPLE="${1:-CaptureHIC_Tristan_1.F1}"
PAIRS="${OUT}/${SAMPLE}.bam_full.pairs.gz"
SORTED="${OUT}/${SAMPLE}.bam_full.sorted.pairs.gz"
DEDUP="${OUT}/${SAMPLE}.bam_full.dedup.pairs.gz"
GENOME_COOL="${OUT}/${SAMPLE}.bam_full.genome.${GENOME_BIN}bp.cool"
CAPTURE_PAIRS="${OUT}/${SAMPLE}.bam_full.capture.pairs.gz"
CAPTURE_CHR11="${OUT}/${SAMPLE}.bam_full.capture_chr11.pairs.gz"
CAPTURE_COOL="${OUT}/${SAMPLE}.bam_full.capture_chr11.${CAPTURE_BIN}bp.cool"

[[ -f "${PAIRS}" ]] || { echo "Missing ${PAIRS}"; exit 1; }

echo "=== Resume from step 2 — $(date) ==="

echo "=== Step 2a/6: sort pairs ==="
pairtools sort --nproc "${THREADS}" "${PAIRS}" -o "${SORTED}"

echo "=== Step 2b/6: dedup ==="
pairtools dedup \
  --nproc-in "${THREADS}" \
  --nproc-out "${THREADS}" \
  --output-stats "${OUT}/${SAMPLE}.bam_full.dedup.stats.txt" \
  --output "${DEDUP}" \
  "${SORTED}"

echo "=== Step 3/6: genome-wide ${GENOME_BIN}bp matrix ==="
cooler cload pairs \
  -c1 2 -p1 3 -c2 4 -p2 5 \
  "${CHROMS}:${GENOME_BIN}" \
  "${DEDUP}" \
  "${GENOME_COOL}"
cooler balance "${GENOME_COOL}" || echo "WARN: genome balance did not fully converge"

echo "=== Step 4/6: filter capture pairs ==="
python3 "${ROOT}/scripts/filter_capture_pairs.py" \
  "${DEDUP}" "${CAPTURE_BED}" \
  -o "${CAPTURE_PAIRS}"

echo "=== Step 5/6: cis-chr11 capture pairs ==="
pairtools select 'chrom1=="chr11" and chrom2=="chr11"' \
  "${CAPTURE_PAIRS}" -o "${CAPTURE_CHR11}"

CAPTURE_COUNT=$(python3 - <<PY
import gzip
print(sum(1 for l in gzip.open("${CAPTURE_CHR11}") if not l.startswith(b"#")))
PY
)

echo "=== Step 6/6: HBB ${CAPTURE_BIN}bp matrix (${CAPTURE_COUNT} pairs) ==="
cooler cload pairs \
  -c1 2 -p1 3 -c2 4 -p2 5 \
  "${CHR11_CHROMS}:${CAPTURE_BIN}" \
  "${CAPTURE_CHR11}" \
  "${CAPTURE_COOL}"
cooler balance "${CAPTURE_COOL}" || echo "WARN: capture balance did not fully converge"

echo "Done — $(date)"
