#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Compute Table S6 genome and VP1 coverage from company BAM files.

This is the coverage calculation used for the revised Table S6.
Local paths and laboratory sample IDs are placeholders.

Command used:
    samtools depth -aa -s -q 0 SAMPLE.sort.bam

-aa reports every reference position, including zero-depth positions.
-s counts overlapping paired reads once.
-q 0 keeps bases regardless of base quality, matching the completed run.

Coverage at threshold T is:
    100 * (positions with depth >= T) / region length

The denominator is each specimen's mapping-reference length, or the
annotated VP1 interval of that reference. Mean depth in Table S6 was
taken from the earlier independent quality assessment and is not
recalculated here.
"""

from __future__ import annotations

import argparse
import csv
import subprocess
from pathlib import Path

SAMTOOLS = Path("<SAMTOOLS_1.23.1>")
BAM_ROOT = Path("<COMPANY_BAM_ROOT>")
THRESHOLDS = (1, 4, 5, 10)


def load_depth(bam: Path, chrom: str, genome_len: int) -> list[int]:
    cmd = [str(SAMTOOLS), "depth", "-aa", "-s", "-q", "0", str(bam)]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    depths = [0] * genome_len
    seen = 0
    for line in proc.stdout.splitlines():
        if not line:
            continue
        ref_name, pos, dep = line.split("\t")[:3]
        if ref_name != chrom:
            continue
        i = int(pos) - 1
        if 0 <= i < genome_len:
            depths[i] = int(dep)
            seen += 1
    if seen != genome_len:
        raise RuntimeError(
            f"{bam.name}: depth positions {seen} != {genome_len} for {chrom}"
        )
    return depths


def coverage_percent(depths: list[int], start_1: int, end_1: int, threshold: int) -> float:
    region = depths[start_1 - 1 : end_1]
    return 100.0 * sum(1 for depth in region if depth >= threshold) / len(region)


def main() -> None:
    parser = argparse.ArgumentParser(description="Compute Table S6 coverage.")
    parser.add_argument(
        "--manifest",
        default=str(Path(__file__).resolve().parents[1] / "data" / "sample_manifest.csv"),
        help="De-identified sample manifest with paper IDs and mapping references",
    )
    parser.add_argument(
        "--out",
        default=str(Path(__file__).resolve().parents[1] / "output" / "Table_S6_coverage.csv"),
    )
    args = parser.parse_args()

    manifest_path = Path(args.manifest)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    rows = []
    with manifest_path.open(encoding="utf-8") as handle:
        for item in csv.DictReader(handle):
            paper_id = item["paper_id"]
            bam = BAM_ROOT / item["bam_folder"] / f"{item['lab_sample_id']}.sort.bam"
            genome_len = int(item["genome_length"])
            vp1_start = int(item["vp1_start"])
            vp1_end = int(item["vp1_end"])
            depths = load_depth(bam, item["depth_chrom"], genome_len)
            rec = {
                "paper_id": paper_id,
                "mapping_reference": item["mapping_reference"],
                "genome_length": genome_len,
                "vp1_coordinates": f"{vp1_start}-{vp1_end}",
            }
            for threshold in THRESHOLDS:
                rec[f"genome_{threshold}x"] = f"{coverage_percent(depths, 1, genome_len, threshold):.2f}"
                rec[f"vp1_{threshold}x"] = f"{coverage_percent(depths, vp1_start, vp1_end, threshold):.2f}"
            rows.append(rec)
            print(
                f"{paper_id} {item['mapping_reference']} "
                f"G4={rec['genome_4x']} V4={rec['vp1_4x']}",
                flush=True,
            )

    fieldnames = [
        "paper_id",
        "mapping_reference",
        "genome_length",
        "vp1_coordinates",
        "genome_1x",
        "genome_4x",
        "genome_5x",
        "genome_10x",
        "vp1_1x",
        "vp1_4x",
        "vp1_5x",
        "vp1_10x",
    ]
    with out_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print("Wrote", out_path)


if __name__ == "__main__":
    main()
