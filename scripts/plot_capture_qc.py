#!/usr/bin/env python3
"""QC summary plot for capture Hi-C (BAM + pairs metrics)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--metrics-json", required=True)
    parser.add_argument("--bam-total", type=int, default=190_638_728)
    parser.add_argument("--bam-mapped", type=int, default=156_974_719)
    parser.add_argument("--bam-on-bait", type=int, default=106_369_942)
    parser.add_argument("--bam-chr11", type=int, default=111_289_202)
    parser.add_argument("-o", "--output", required=True)
    parser.add_argument("--title", default="Capture Hi-C QC")
    args = parser.parse_args()

    m = json.loads(Path(args.metrics_json).read_text())
    total = args.bam_total
    mapped = args.bam_mapped
    on_bait = args.bam_on_bait
    chr11 = args.bam_chr11
    span = 5382150 - 5122798
    genome = 3_088_269_832
    enrich = (on_bait / total) / (span / genome)

    fig, axes = plt.subplots(1, 3, figsize=(14, 4))

    labels = ["On HBB baits", "Other chr11", "Other mapped", "Unmapped"]
    vals = [
        on_bait / 1e6,
        (chr11 - on_bait) / 1e6,
        (mapped - chr11) / 1e6,
        (total - mapped) / 1e6,
    ]
    colors = ["#2ca02c", "#98df8a", "#aec7e8", "#d62728"]
    axes[0].barh(labels, vals, color=colors)
    axes[0].set_xlabel("Million reads")
    axes[0].set_title(f"Read distribution ({total/1e6:.1f}M reads)")
    for i, v in enumerate(vals):
        axes[0].text(v + 0.5, i, f"{100 * v * 1e6 / total:.1f}%", va="center", fontsize=9)

    axes[1].bar(
        ["Random\nexpectation", "Observed\non baits"],
        [100 * span / genome, 100 * on_bait / total],
        color=["#cccccc", "#2ca02c"],
    )
    axes[1].set_ylabel("% of reads")
    axes[1].set_title(f"Capture enrichment (~{enrich:,.0f}×)")
    axes[1].set_yscale("log")

    pair_labels = ["Cis", "Trans", "Valid orient.", "Same strand"]
    pair_vals = [
        m.get("pct_cis", 0),
        m.get("pct_trans", 0),
        m.get("pct_valid_orientation_cis", 0),
        m.get("pct_same_strand_cis", 0),
    ]
    axes[2].bar(pair_labels, pair_vals, color=["#1f77b4", "#ff7f0e", "#9467bd", "#8c564b"])
    axes[2].set_ylim(0, 105)
    axes[2].set_ylabel("% of pairs")
    axes[2].set_title(f"Hi-C pairs (n={m.get('total_pairs', 0):,})")
    for i, v in enumerate(pair_vals):
        axes[2].text(i, v + 1, f"{v:.1f}%", ha="center", fontsize=9)

    fig.suptitle(args.title, fontsize=13, y=1.02)
    fig.tight_layout()
    fig.savefig(args.output, dpi=150, bbox_inches="tight")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
