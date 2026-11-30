#!/usr/bin/env python3
"""Keep Hi-C pairs with at least one end overlapping capture bait regions."""

from __future__ import annotations

import argparse
import gzip
import sys

import bioframe as bf


def open_text(path: str):
    if path == "-":
        return sys.stdin
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def write_text(path: str):
    if path == "-":
        return sys.stdout
    if path.endswith(".gz"):
        return gzip.open(path, "wt")
    return open(path, "w")


def overlaps_capture(chrom: str, pos: int, capture: dict[str, list[tuple[int, int]]]) -> bool:
    if chrom not in capture:
        return False
    for start, end in capture[chrom]:
        if start <= pos < end:
            return True
    return False


def load_capture_bed(path: str) -> dict[str, list[tuple[int, int]]]:
    bed = bf.read_table(path, schema="bed3")
    capture: dict[str, list[tuple[int, int]]] = {}
    for chrom, start, end in zip(bed["chrom"], bed["start"], bed["end"], strict=True):
        capture.setdefault(str(chrom), []).append((int(start), int(end)))
    for chrom in capture:
        capture[chrom].sort()
    return capture


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pairs", help="Input .pairs or .pairs.gz (sorted)")
    parser.add_argument("capture_bed", help="Capture bait BED (bed3)")
    parser.add_argument(
        "-o",
        "--output",
        default="-",
        help="Output .pairs.gz path (default: stdout)",
    )
    parser.add_argument(
        "--both-ends",
        action="store_true",
        help="Require both ends to overlap capture (default: at least one end)",
    )
    args = parser.parse_args()

    capture = load_capture_bed(args.capture_bed)
    kept = 0
    total = 0

    with open_text(args.pairs) as fin, write_text(args.output) as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            total += 1
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 7:
                continue
            chrom1, pos1, chrom2, pos2 = cols[1], int(cols[2]), cols[3], int(cols[4])
            hit1 = overlaps_capture(chrom1, pos1, capture)
            hit2 = overlaps_capture(chrom2, pos2, capture)
            keep = hit1 and hit2 if args.both_ends else hit1 or hit2
            if keep:
                kept += 1
                fout.write(line)

    print(f"capture filter: kept {kept:,} / {total:,} pairs", file=sys.stderr)


if __name__ == "__main__":
    main()
