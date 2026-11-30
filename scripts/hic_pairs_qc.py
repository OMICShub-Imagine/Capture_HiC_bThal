#!/usr/bin/env python3
"""Hi-C / capture Hi-C QC from .pairs.gz"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import sys
from collections import Counter
from pathlib import Path


def load_bed(path: str) -> list[tuple[str, int, int]]:
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("chr"):
                c, s, e = line.split()[:3]
                out.append((c, int(s), int(e)))
    return out


def on_bait(chrom: str, pos: int, bed: list[tuple[str, int, int]]) -> bool:
    return any(c == chrom and s <= pos < e for c, s, e in bed)


def cis_distance(chrom1: str, pos1: int, chrom2: str, pos2: int) -> int | None:
    if chrom1 != chrom2:
        return None
    return abs(pos1 - pos2)


def log_bin(dist: int) -> str:
    if dist <= 0:
        return "0"
    exp = int(math.floor(math.log10(dist)))
    lo = 10**exp
    hi = 10 ** (exp + 1)
    return f"{lo}-{hi}"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("pairs")
    parser.add_argument("capture_bed")
    parser.add_argument("-o", "--output-json", default=None)
    args = parser.parse_args()

    bed = load_bed(args.capture_bed)
    n = 0
    cis = trans = 0
    bait_bait = bait_other = 0
    strands = Counter()
    short = Counter()  # cis distance bins
    trans_chr = Counter()
    chr11_cis_dist = []

    for line in gzip.open(args.pairs, "rt"):
        if line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 7:
            continue
        chrom1, pos1, chrom2, pos2 = cols[1], int(cols[2]), cols[3], int(cols[4])
        s1, s2 = cols[5], cols[6]
        n += 1

        b1, b2 = on_bait(chrom1, pos1, bed), on_bait(chrom2, pos2, bed)
        if b1 and b2:
            bait_bait += 1
        elif b1 or b2:
            bait_other += 1

        if chrom1 == chrom2:
            cis += 1
            d = abs(pos1 - pos2)
            short[log_bin(d)] += 1
            strands[f"{s1}{s2}"] += 1
            if chrom1 == "chr11" and d <= 2_000_000:
                chr11_cis_dist.append(d)
        else:
            trans += 1
            trans_chr[chrom2 if b1 else chrom1] += 1

    def pct(x: int) -> float:
        return round(100 * x / n, 2) if n else 0.0

    # valid Hi-C cis: ++ and -- are "same strand" (often invalid/religation); +- and -+ are valid
    valid_orient = strands["+-"] + strands["-+"]
    invalid_orient = strands["++"] + strands["--"]

    metrics = {
        "total_pairs": n,
        "cis_pairs": cis,
        "trans_pairs": trans,
        "pct_cis": pct(cis),
        "pct_trans": pct(trans),
        "bait_bait_pairs": bait_bait,
        "bait_other_pairs": bait_other,
        "pct_bait_bait": pct(bait_bait),
        "pct_bait_other": pct(bait_other),
        "cis_strand_++": strands["++"],
        "cis_strand_--": strands["--"],
        "cis_strand_+-": strands["+-"],
        "cis_strand_-+": strands["-+"],
        "pct_valid_orientation_cis": round(100 * valid_orient / cis, 2) if cis else 0,
        "pct_same_strand_cis": round(100 * invalid_orient / cis, 2) if cis else 0,
        "cis_lt_1kb": sum(v for k, v in short.items() if k in ("0", "1-10")),
        "cis_lt_10kb": sum(
            v for k, v in short.items() if k in ("0", "1-10", "10-100", "100-1000", "1000-10000")
        ),
        "cis_lt_100kb": sum(
            v
            for k, v in short.items()
            if k in ("0", "1-10", "10-100", "100-1000", "1000-10000", "10000-100000")
        ),
        "cis_gte_1Mb": sum(v for k, v in short.items() if k in ("1000000-10000000", "10000000-100000000")),
        "top_trans_partners": trans_chr.most_common(8),
        "cis_distance_bins": dict(sorted(short.items(), key=lambda x: x[0])),
    }

    if chr11_cis_dist:
        ds = sorted(chr11_cis_dist)
        metrics["chr11_cis_median_bp"] = ds[len(ds) // 2]
        metrics["chr11_cis_mean_kb"] = round(sum(ds) / len(ds) / 1000, 1)

    print(json.dumps(metrics, indent=2))
    if args.output_json:
        Path(args.output_json).write_text(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
