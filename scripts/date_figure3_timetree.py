#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Time-calibrate the Figure 3 maximum-likelihood tree.

Run this after scripts/run_evd68_phylogeny.py.
The submitted Figure 3 is the rectangular time tree drawn by this step.

Placeholder:
  <TREETIME_0.12.1>  TreeTime executable from package phylo-treetime 0.12.1
  <RSCRIPT_4.3.1>    Rscript used for plotting

The trimmed alignment and maximum-likelihood tree are produced by
run_evd68_phylogeny.py and are not included in this repository.
Tip dates are in data/tip_dates.csv.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = REPO_ROOT / "output" / "figure3"
TREE = FIG_DIR / "evd68_7samples_ml.treefile"
ALN = FIG_DIR / "evd68_aligned_trimmed.fasta"
DATES = REPO_ROOT / "data" / "tip_dates.csv"
TREETIME = Path("<TREETIME_0.12.1>")
RSCRIPT = Path("<RSCRIPT_4.3.1>")
PLOT_SCRIPT = Path(__file__).resolve().parent / "plot_figure3_timetree.R"
CLOCK_DIR = FIG_DIR / "clock_keeproot"
DATE_DIR = FIG_DIR / "treetime_keeproot"


def run_cmd(cmd: list[str], log_path: Path) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("w", encoding="utf-8") as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed ({proc.returncode}): {' '.join(cmd)}")


def strip_nexus(nexus_path: Path, nwk_path: Path) -> None:
    text = nexus_path.read_text(encoding="utf-8")
    match = re.search(r"Tree tree1=(.*);\s*End;", text, re.S)
    if not match:
        raise RuntimeError(f"Could not find the TreeTime tree in {nexus_path}")
    tree = re.sub(r"\[&[^\]]*\]", "", match.group(1))
    nwk_path.write_text(tree + ";\n", encoding="utf-8")


def main() -> None:
    for path in (TREE, ALN, DATES):
        if not path.exists():
            raise FileNotFoundError(path)

    print("=== TreeTime clock ===", flush=True)
    run_cmd(
        [
            str(TREETIME),
            "clock",
            "--tree",
            str(TREE),
            "--dates",
            str(DATES),
            "--aln",
            str(ALN),
            "--keep-root",
            "--outdir",
            str(CLOCK_DIR),
            "--verbose",
            "2",
        ],
        FIG_DIR / "treetime_clock.log",
    )

    print("=== TreeTime dating ===", flush=True)
    run_cmd(
        [
            str(TREETIME),
            "--tree",
            str(TREE),
            "--aln",
            str(ALN),
            "--dates",
            str(DATES),
            "--keep-root",
            "--confidence",
            "--rng-seed",
            "891677",
            "--outdir",
            str(DATE_DIR),
            "--verbose",
            "2",
        ],
        FIG_DIR / "treetime_dating.log",
    )

    strip_nexus(DATE_DIR / "timetree.nexus", FIG_DIR / "timetree_clean.nwk")
    meta_src = REPO_ROOT / "data" / "reference_metadata.csv"
    (FIG_DIR / "reference_metadata.csv").write_text(
        meta_src.read_text(encoding="utf-8"), encoding="utf-8"
    )

    print("=== Figure 3 time tree ===", flush=True)
    run_cmd(
        [str(RSCRIPT), str(PLOT_SCRIPT), str(FIG_DIR)],
        FIG_DIR / "plot_figure3_timetree.log",
    )
    print("DONE", FIG_DIR, flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR", exc, file=sys.stderr)
        raise
