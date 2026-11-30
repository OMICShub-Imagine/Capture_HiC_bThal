# Molecular mechanisms underlying persistence of fetal hemoglobin associated with large deletions in the β-globin locus

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24680226.svg)](https://doi.org/10.5281/zenodo.24680226)

Code accompanying capture Hi-C analysis of the human β-globin locus (*HBB* cluster, chr11) in β-thalassemia cell lines carrying engineered 7.4 kb deletions and inversions near *HBB*. The experiments ask how large cis-regulatory edits reshape 3D chromatin organization and whether those changes relate to persistent fetal hemoglobin (HbF) expression.

This repository focuses on data processing: from merged alignment files through contact-pair extraction, matrix building, QC, and DpnII fragment–level contact counts in the capture window. Some scripts to generate plots are included but optional; they are not required to reproduce the core processed data.

---

## Analysis region

| Item | Coordinates (hg38) |
|------|---------------------|
| **Capture baits** | [`reference/HBB_capture_probes.bed`](reference/HBB_capture_probes.bed) (~568 probes) |
| **Analysis window** | chr11:5,122,798–5,382,150 (~259 kb) |
| **Restriction enzyme (downstream)** | DpnII (GATC); cut sites in [`reference/HBB_DpnII_sites.bed`](reference/HBB_DpnII_sites.bed) |

---

## Pipeline overview

```mermaid
flowchart LR
  subgraph upstream [Upstream — external to this repo]
    FASTQ[Aviti FASTQ]
    ALIGN[Align + merge PE BAM]
    FASTQ --> ALIGN
  end

  subgraph core [Core processing — this repo]
    BAM[merged BAM]
    PAIRS[.pairs.gz]
    DEDUP[dedup pairs]
    GENOME[genome-wide .cool]
    CAP[chr11 capture .cool]
    FRAG[DpnII fragment counts]
    BAM --> PAIRS --> DEDUP
    DEDUP --> GENOME
    DEDUP --> CAP --> FRAG
  end

  subgraph optional [Optional]
    QC[QC metrics + plots]
    FIGS[manuscript figures]
    CAP --> QC
    FRAG --> FIGS
  end

  ALIGN --> BAM
```

### Stage 0 - Aviti FASTQ to merged BAM (upstream)

Capture Hi-C libraries were sequenced on an Element Aviti instrument. Reads were aligned to **hg38** as merged paired-end BAMs using an aligner configured for Hi-C–style local/split mapping (soft clipping at ligation junctions), consistent with the Open2C / pairtools recommendation for chimeric read handling:

- **BWA-MEM** with **`-SP`** (suppress hard clipping of supplementary alignments; paired-end mode suitable for split reads), and/or
- **Bowtie2 `--local`** (local alignment mode; analogous to the default parsing mode assumed by `pairtools parse` for Bowtie2 BAMs)

Read names in the delivered BAMs include ligation junction metadata (e.g. `:CGA+ATA`), indicating that reads were pre-split at restriction sites before alignment.

**Entry point for code in this repo:** one merged BAM per sample.

### Stage 1 - BAM to contact pairs to `.cool` matrices

Main driver: [`run_full_bam.sh`](run_full_bam.sh)  
Alternative (uses `pairtools parse` directly): [`run_pairtools.sh`](run_pairtools.sh)

| Step | Tool / script | Output |
|------|---------------|--------|
| 1 | [`scripts/bam_to_pairs.py`](scripts/bam_to_pairs.py) | `{sample}.bam_full.pairs.gz` |
| 2 | `pairtools sort` + `pairtools dedup` | `{sample}.bam_full.dedup.pairs.gz` |
| 3 | `cooler cload pairs` (5 kb, genome-wide) | `{sample}.bam_full.genome.5000bp.cool` |
| 4 | [`scripts/filter_capture_pairs.py`](scripts/filter_capture_pairs.py) | `{sample}.bam_full.capture.pairs.gz` |
| 5 | `pairtools select` (cis chr11) | `{sample}.bam_full.capture_chr11.pairs.gz` |
| 6 | `cooler cload pairs` (1 kb, chr11 capture) | `{sample}.bam_full.capture_chr11.1000bp.cool` |
| 7 | QC | [`scripts/hic_pairs_qc.py`](scripts/hic_pairs_qc.py), [`scripts/plot_capture_qc.py`](scripts/plot_capture_qc.py) |

```bash
# One sample (from repo root)
bash run_full_bam.sh /path/to/CaptureHIC_1.bam

# Resume from existing .pairs.gz (skip BAM parsing)
bash run_full_bam_resume.sh CaptureHIC_1

# Extra post-processing (mcool, QC replot)
bash run_postprocess_full.sh CaptureHIC_1
```

Logs and outputs are written under `output/` (not tracked in git).

**Key design choices**

- **Alignment mode:** Local/split-read mapping (`BWA -SP` and/or Bowtie2 `--local`) so ligation junctions are represented as supplementary/soft-clipped alignments rather than discarded as unmapped chimeras — the same assumption underlying `pairtools parse` for Bowtie2.
- **Pair extraction:** We initially tested `pairtools parse` on these BAMs ([`run_pairtools.sh`](run_pairtools.sh)). For the production matrices, pairs were extracted with [`scripts/bam_to_pairs.py`](scripts/bam_to_pairs.py): for each primary, properly mapped read1, mate coordinates were taken from the BAM record and written in `.pairs` format (canonical chromosomes only; BAM duplicate flags ignored so deduplication is done by `pairtools dedup`). Secondary and supplementary alignments are skipped in this path.
- Pairs are extracted from **full-genome** alignments (not pre-filtered to chr11), then capture pairs are selected by bait overlap.
- Capture matrices are built at **1 kb** on **chr11 cis** pairs with at least one end on a capture bait.
- ICE balancing is attempted (`cooler balance`); convergence warnings are tolerated for sparse capture data.

### Stage 2 - DpnII fragment contact counts

Fragment-level matrices aggregate 1 kb cooler bins onto DpnII restriction fragments (~400–500 bp) within the capture interval, then normalize to RPM (reads per million in region). Implementation: [`scripts/plot_capture_fragment_panels.py`](scripts/plot_capture_fragment_panels.py) (`build_fragment_matrix`, `virtual4c_fragment_density`) and shared utilities in [`scripts/region_plot_utils.py`](scripts/region_plot_utils.py).

```bash
# Build fragment-resolution matrices (skip figure panels if desired)
python scripts/plot_capture_fragment_panels.py --skip-profiles --skip-matrices  # adjust flags as needed
```

Core operations:

1. Load `{sample}.bam_full.capture_chr11.1000bp.cool` (raw counts).
2. Map 1 kb bins to DpnII fragments by overlap weights.
3. Aggregate 2D contacts: **F = W B Wᵀ**.
4. RPM-normalize per sample; optional 7-fragment running mean.

### Stage 3 - Downstream analysis & figures (optional)

Not required to reproduce processed matrices. Includes:

| Script | Purpose |
|--------|---------|
| [`scripts/run_chic_plot_viewpoints.py`](scripts/run_chic_plot_viewpoints.py) | HiCExplorer capture Hi-C (`chicViewpoint`, background model) |
| [`scripts/run_hicexplorer.sh`](scripts/run_hicexplorer.sh) | Regional TAD calling + `hicPlotTADs` |
| [`scripts/plot_capture_fragment_panels.py`](scripts/plot_capture_fragment_panels.py) | Fragment-resolution profiles & locus composites |
| [`scripts/plot_capture3c_anchor.py`](scripts/plot_capture3c_anchor.py) | Virtual 4C / Capture-C–style anchor profiles |
| other `scripts/plot_*.py` | Exploratory / manuscript-specific figures |

---

## Repository layout

```
.
├── run_full_bam.sh
├── run_full_bam_resume.sh
├── run_batch_samples.sh
├── reference/
│   ├── hg38.chrom.sizes
│   ├── chr11.hg38.chrom.sizes
│   ├── HBB_capture_probes.bed
│   ├── HBB_DpnII_sites.bed
│   ├── HBB_3c_anchors.tsv       # viewpoints
└── scripts/
    ├── bam_to_pairs.py
    ├── filter_capture_pairs.py
    ├── hic_pairs_qc.py
    ├── plot_capture_qc.py
    ├── plot_capture_fragment_panels.py
    └── region_plot_utils.py
```

---

## Requirements

**System:** Linux or macOS; `samtools` and [`pairtools`](https://github.com/open2c/pairtools) on `PATH`.

**Python:** 3.11+ (developed with 3.12). Core processing packages:

- `pysam`, `cooler`, `bioframe`, `numpy`, `pandas`
- `cooltools` (insulation / some downstream steps)
- `matplotlib` (QC plots only)

HiCExplorer 3.7.x is needed only for optional capture-C and TAD workflows (`chicViewpoint`, `hicFindTADs`, etc.).

```bash
python -m venv .venv
source .venv/bin/activate
pip install pysam cooler pairtools bioframe numpy pandas cooltools matplotlib
# optional: pip install hicexplorer==3.7.2
```

---

## Output naming convention

| File | Meaning |
|------|---------|
| `{sample}.bam_full.pairs.gz` | All canonical-chromosome pairs from BAM |
| `{sample}.bam_full.dedup.pairs.gz` | PCR-deduplicated pairs |
| `{sample}.bam_full.genome.5000bp.cool` | Genome-wide 5 kb matrix |
| `{sample}.bam_full.capture.pairs.gz` | Pairs with ≥1 bait overlap |
| `{sample}.bam_full.capture_chr11.pairs.gz` | Cis chr11 capture pairs |
| `{sample}.bam_full.capture_chr11.1000bp.cool` | **Primary input** for locus analysis |
| `{sample}.bam_full.hic_qc_metrics.json` | Capture Hi-C QC summary |

---

## Data and code availability

| Resource | Persistent identifier |
|----------|------------------------|
| **Capture Hi-C data** (processed matrices and related files) | [10.5281/zenodo.21809726](https://doi.org/10.5281/zenodo.21809726) |
| **This analysis code** (archived release **v1.0.1**) | [10.5281/zenodo.24680226](https://doi.org/10.5281/zenodo.24680226) |
| **All code versions (concept DOI)** | [10.5281/zenodo.24680225](https://doi.org/10.5281/zenodo.24680225) |
| **Development repository** | [github.com/OMICShub-Imagine/Capture_HiC_bThal](https://github.com/OMICShub-Imagine/Capture_HiC_bThal) |

Reproduce the archived version: download [Zenodo record 24680226](https://zenodo.org/records/24680226), or clone the repository and check out tag [`v1.0.1`](https://github.com/OMICShub-Imagine/Capture_HiC_bThal/releases/tag/v1.0.1).

---

## Citation

If you use this code, please cite the accompanying manuscript:

**Felix et al. (2026).** *Molecular mechanisms underlying persistence of fetal hemoglobin associated with large deletions in the β-globin locus.*

Also cite the archived code (v1.0.1): https://doi.org/10.5281/zenodo.24680226

---

## Contact

Issues and pull requests are welcome on GitHub. For questions about the manuscript, contact the corresponding author.
