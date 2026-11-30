#!/usr/bin/env bash
# Full BAM run: all canonical-chromosome pairs to dedup to genome + HBB capture maps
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

export DYLD_LIBRARY_PATH="${VENV}/lib/python3.12/site-packages/pysam:${DYLD_LIBRARY_PATH:-}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${OUT}/.mplconfig}"
export PATH="${ROOT}/bin:${PATH}"

source "${VENV}/bin/activate"
mkdir -p "${OUT}" "${MPLCONFIGDIR}"

BAM="${1:-${ROOT}/CaptureHIC_Tristan_1.bam}"
SAMPLE="$(basename "${BAM}" .bwa.bam)"
SAMPLE="$(basename "${SAMPLE}" .bam)"
GENOTYPE="${GENOTYPE:-$(python3 "${ROOT}/scripts/lookup_genotype.py" "${SAMPLE}" 2>/dev/null || echo "${SAMPLE}")}"
LOG="${LOG:-${OUT}/${SAMPLE}.pipeline.log}"
exec >> "${LOG}" 2>&1

PAIRS="${OUT}/${SAMPLE}.bam_full.pairs.gz"
SORTED="${OUT}/${SAMPLE}.bam_full.sorted.pairs.gz"
DEDUP="${OUT}/${SAMPLE}.bam_full.dedup.pairs.gz"
GENOME_COOL="${OUT}/${SAMPLE}.bam_full.genome.${GENOME_BIN}bp.cool"
CAPTURE_PAIRS="${OUT}/${SAMPLE}.bam_full.capture.pairs.gz"
CAPTURE_CHR11="${OUT}/${SAMPLE}.bam_full.capture_chr11.pairs.gz"
CAPTURE_COOL="${OUT}/${SAMPLE}.bam_full.capture_chr11.${CAPTURE_BIN}bp.cool"

echo "========================================"
echo "Full BAM Hi-C run — $(date)"
echo "Sample:      ${SAMPLE}"
echo "Genotype:    ${GENOTYPE}"
echo "BAM:         ${BAM}"
echo "Chromosomes: ${CHROMS}"
echo "Threads:     ${THREADS}"
echo "Genome bin:  ${GENOME_BIN} bp"
echo "Capture bin: ${CAPTURE_BIN} bp"
echo "========================================"

echo "=== Step 1/6: BAM → all canonical pairs ==="
python3 "${ROOT}/scripts/bam_to_pairs.py" \
  "${BAM}" \
  --chromsizes "${CHROMS}" \
  --include-duplicate-reads \
  -o "${PAIRS}"

echo "=== Step 2/6: sort + dedup ==="
pairtools sort --nproc "${THREADS}" "${PAIRS}" -o "${SORTED}"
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

echo "=== Step 4/6: filter capture pairs (≥1 bait end) ==="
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
if [[ "${CAPTURE_COUNT}" -eq 0 ]]; then
  echo "ERROR: no chr11 capture pairs after full run." >&2
  exit 1
fi

cooler cload pairs \
  -c1 2 -p1 3 -c2 4 -p2 5 \
  "${CHR11_CHROMS}:${CAPTURE_BIN}" \
  "${CAPTURE_CHR11}" \
  "${CAPTURE_COOL}"
cooler balance "${CAPTURE_COOL}" || echo "WARN: capture balance did not fully converge"

echo "=== Step 7/7: QC ==="
pairtools stats "${DEDUP}" -o "${OUT}/${SAMPLE}.bam_full.hic_qc_pairtools.stats.txt"
python3 "${ROOT}/scripts/hic_pairs_qc.py" \
  "${CAPTURE_PAIRS}" "${CAPTURE_BED}" \
  -o "${OUT}/${SAMPLE}.bam_full.hic_qc_metrics.json"
python3 "${ROOT}/scripts/plot_capture_qc.py" \
  --metrics-json "${OUT}/${SAMPLE}.bam_full.hic_qc_metrics.json" \
  --bam-total "$(samtools view -c "${BAM}")" \
  --bam-mapped "$(samtools view -c -F 4 "${BAM}")" \
  --bam-on-bait "$(samtools view -c -L "${CAPTURE_BED}" "${BAM}")" \
  --bam-chr11 "$(samtools view -c "${BAM}" chr11 2>/dev/null || echo 0)" \
  -o "${OUT}/${SAMPLE}.bam_full.qc_capture_hic.png" \
  --title "${SAMPLE} (${GENOTYPE}) — capture Hi-C QC"
python3 "${ROOT}/scripts/plot_hbb_contact_map.py" \
  "${CAPTURE_COOL}" --region "chr11:5122798-5382150" \
  -o "${OUT}/${SAMPLE}.bam_full.HBB_contact_map.png"

echo
echo "Done — $(date)"
echo "  All pairs:     ${PAIRS}"
echo "  Dedup pairs:   ${DEDUP}"
echo "  Genome map:    ${GENOME_COOL}"
echo "  Capture pairs: ${CAPTURE_PAIRS}"
echo "  HBB map:       ${CAPTURE_COOL}"
echo "  Stats:         ${OUT}/${SAMPLE}.bam_full.dedup.stats.txt"
echo "  Log:           ${LOG}"
