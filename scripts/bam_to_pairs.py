#!/usr/bin/env python3
"""Extract Hi-C .pairs from merged PE BAM (full genome or capture-filtered)."""

from __future__ import annotations

import argparse
import gzip
import subprocess
import sys

import pysam


def load_chromsizes(path: str) -> dict[str, int]:
    chromsizes: dict[str, int] = {}
    with open(path) as fh:
        for line in fh:
            chrom, size = line.split()[:2]
            chromsizes[chrom] = int(size)
    return chromsizes


def load_bed(path: str) -> list[tuple[str, int, int]]:
    intervals: list[tuple[str, int, int]] = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("track", "browser", "#")):
                continue
            chrom, start, end = line.split()[:3]
            if chrom.startswith("chr"):
                intervals.append((chrom, int(start), int(end)))
    return intervals


def overlaps(chrom: str, pos: int, bed: list[tuple[str, int, int]]) -> bool:
    return any(c == chrom and start <= pos < end for c, start, end in bed)


def open_out(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "wt")
    return open(path, "w")


def write_header(fh, chromsizes: dict[str, int]) -> None:
    fh.write("## pairs format v1.0.0\n")
    fh.write("#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type\n")
    for chrom, size in chromsizes.items():
        fh.write(f"#chromsize: {chrom} {size}\n")


def iter_alignments(bam_path: str, bed_path: str | None):
    if bed_path:
        cmd = ["samtools", "view", "-L", bed_path, "-u", bam_path]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE)
        assert proc.stdout is not None
        with pysam.AlignmentFile(proc.stdout, "rb") as bam:
            for read in bam:
                yield read
        proc.wait()
        if proc.returncode != 0:
            raise RuntimeError(f"samtools view -L failed with code {proc.returncode}")
        return

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam:
            yield read


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bam", help="Merged paired-end BAM")
    parser.add_argument("-o", "--output", required=True, help="Output .pairs.gz")
    parser.add_argument(
        "--chromsizes",
        required=True,
        help="Allowed chromosomes and sizes (pairs outside this set are skipped)",
    )
    parser.add_argument(
        "--capture-bed",
        default=None,
        help="Optional capture BED; use with --use-bed to restrict input reads",
    )
    parser.add_argument(
        "--use-bed",
        action="store_true",
        help="Stream only reads overlapping --capture-bed via samtools -L",
    )
    parser.add_argument(
        "--require-bait",
        action="store_true",
        help="Keep pairs with at least one end on --capture-bed",
    )
    parser.add_argument(
        "--both-ends-on-bait",
        action="store_true",
        help="Keep pairs only when both ends overlap --capture-bed",
    )
    parser.add_argument("--min-mapq", type=int, default=1)
    parser.add_argument(
        "--include-duplicate-reads",
        action="store_true",
        help="Do not skip reads flagged duplicate in BAM (Hi-C dedup is done later)",
    )
    args = parser.parse_args()

    if args.use_bed and not args.capture_bed:
        parser.error("--use-bed requires --capture-bed")
    if (args.require_bait or args.both_ends_on_bait) and not args.capture_bed:
        parser.error("bait filtering requires --capture-bed")

    allowed = set(load_chromsizes(args.chromsizes))
    chromsizes = load_chromsizes(args.chromsizes)
    bait = load_bed(args.capture_bed) if args.capture_bed else []

    emitted = scanned = skipped_chrom = 0

    with open_out(args.output) as out:
        write_header(out, chromsizes)
        for read in iter_alignments(args.bam, args.capture_bed if args.use_bed else None):
            scanned += 1
            if (
                read.is_secondary
                or read.is_supplementary
                or (read.is_duplicate and not args.include_duplicate_reads)
                or not read.is_paired
                or not read.is_read1
                or read.is_unmapped
                or read.mate_is_unmapped
                or read.mapping_quality < args.min_mapq
            ):
                continue

            chrom1 = read.reference_name
            chrom2 = read.next_reference_name
            if chrom1 not in allowed or chrom2 not in allowed:
                skipped_chrom += 1
                continue

            pos1 = read.reference_start + 1
            pos2 = read.next_reference_start + 1
            strand1 = "-" if read.is_reverse else "+"
            strand2 = "-" if read.mate_is_reverse else "+"

            if bait:
                hit1 = overlaps(chrom1, pos1, bait)
                hit2 = overlaps(chrom2, pos2, bait)
                if args.both_ends_on_bait and not (hit1 and hit2):
                    continue
                if args.require_bait and not (hit1 or hit2):
                    continue

            out.write(
                f"{read.query_name}\t{chrom1}\t{pos1}\t{chrom2}\t{pos2}\t"
                f"{strand1}\t{strand2}\tUU\n"
            )
            emitted += 1

            if scanned % 10_000_000 == 0:
                print(
                    f"scanned {scanned:,} | emitted {emitted:,} | skipped_chrom {skipped_chrom:,}",
                    file=sys.stderr,
                )

    print(
        f"done: scanned {scanned:,}, emitted {emitted:,}, skipped_chrom {skipped_chrom:,}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
