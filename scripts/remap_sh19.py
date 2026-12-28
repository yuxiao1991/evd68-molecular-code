#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Remap SH19 reads and call 4x N-masked consensus sequences.

This is the SH19 remapping workflow used before Figure 3.
Local paths and the laboratory sample ID are placeholders.
Figure 3 uses the MH341716.1 remapped consensus.
"""

from __future__ import annotations

import csv
import subprocess
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "output" / "SH19_remap"
BOWTIE2_BUILD = Path("<BOWTIE2_BUILD_2.5.5>")
BOWTIE2_ALIGN = Path("<BOWTIE2_ALIGN_2.5.5>")
SAMTOOLS = Path("<SAMTOOLS_1.23.1>")
READ_DIR = Path("<SH19_PRIMER_TRIMMED_READ_DIR>")
R1 = READ_DIR / "<SH19_LAB_SAMPLE_ID>.trimmed.R1.fq.gz"
R2 = READ_DIR / "<SH19_LAB_SAMPLE_ID>.trimmed.R2.fq.gz"
RU = READ_DIR / "<SH19_LAB_SAMPLE_ID>.singletons.fq.gz"
REF_FASTA_DIR = Path("<SH19_REFERENCE_FASTA_DIR>")

REFS = {
    "PQ895337.1": "A2/D3",
    "MH341716.1": "B3",
    "PV018745.1": "B3",
    "MW697453.1": "B3",
}

MIN_BASEQ = 20
MIN_DEPTH = 4
MIN_MAPQ = 10
WRAP = 70


def read_fasta(path: Path) -> tuple[str, str]:
    name = None
    chunks: list[str] = []
    with path.open(encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    break
                name = line[1:].split()[0]
            else:
                chunks.append(line)
    seq = "".join(chunks).upper().replace("U", "T")
    return name or path.stem, seq


def write_fasta(path: Path, name: str, seq: str) -> None:
    with path.open("w", encoding="ascii", newline="\n") as handle:
        handle.write(f">{name}\n")
        for i in range(0, len(seq), WRAP):
            handle.write(seq[i : i + WRAP] + "\n")


def run(cmd: list[str], log_path: Path | None = None) -> None:
    print("RUN", " ".join(cmd), flush=True)
    if log_path is None:
        proc = subprocess.run(cmd, check=False)
    else:
        with log_path.open("w", encoding="utf-8", errors="replace") as log:
            proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed ({proc.returncode}): {' '.join(cmd)}")


def parse_pileup_bases(bases: str, quals: str) -> tuple[int, dict[str, int]]:
    counts = {"A": 0, "C": 0, "G": 0, "T": 0}
    depth = 0
    i = 0
    q = 0
    n = len(bases)
    while i < n:
        ch = bases[i]
        if ch == "^":
            i += 2
            continue
        if ch == "$":
            i += 1
            continue
        if ch in "+-":
            i += 1
            num = []
            while i < n and bases[i].isdigit():
                num.append(bases[i])
                i += 1
            i += int("".join(num) or "0")
            continue
        depth += 1
        qv = ord(quals[q]) - 33 if q < len(quals) else 0
        q += 1
        base = ch.upper()
        if base in ".,":
            base = "."
        if qv >= MIN_BASEQ:
            if base == ".":
                counts["."] = counts.get(".", 0) + 1
            elif base in counts:
                counts[base] += 1
        i += 1
    return depth, counts


def call_consensus(ref_seq: str, bam: Path, ref_fa: Path) -> tuple[str, dict]:
    cmd = [
        str(SAMTOOLS),
        "mpileup",
        "-aa",
        "-A",
        "-B",
        "-d",
        "1000000",
        "-Q",
        "0",
        "-q",
        str(MIN_MAPQ),
        "--ff",
        "UNMAP,SECONDARY,QCFAIL,SUPPLEMENTARY",
        "-f",
        str(ref_fa),
        str(bam),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr.strip())
    consensus = []
    covered4 = 0
    mixed = 0
    for line in proc.stdout.splitlines():
        if not line or line.startswith("["):
            continue
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        ref_base, bases, quals = parts[2], parts[4], parts[5]
        if bases == "*":
            consensus.append("N")
            continue
        cov, counts = parse_pileup_bases(bases, quals)
        matches = counts.pop(".", 0)
        rb = ref_base.upper()
        if rb in counts:
            counts[rb] += matches
        total = sum(counts.values())
        if cov < MIN_DEPTH or total < MIN_DEPTH:
            consensus.append("N")
            continue
        covered4 += 1
        major_base, major_n = max(counts.items(), key=lambda item: item[1])
        n_best = sum(1 for v in counts.values() if v == major_n)
        if n_best > 1:
            consensus.append("N")
            mixed += 1
        else:
            consensus.append(major_base)
    seq = "".join(consensus)
    if len(seq) != len(ref_seq):
        raise RuntimeError(f"Consensus length {len(seq)} != reference {len(ref_seq)}")
    stats = {
        "length": len(seq),
        "nonN": len(seq) - seq.count("N"),
        "N_percent": 100.0 * seq.count("N") / len(seq),
        "coverage_4x_pct": 100.0 * covered4 / len(seq),
        "tied_sites": mixed,
    }
    return seq, stats


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ref_dir = OUT / "references"
    ref_dir.mkdir(exist_ok=True)
    bam_dir = OUT / "bam"
    bam_dir.mkdir(exist_ok=True)
    cons_dir = OUT / "consensus_4x"
    cons_dir.mkdir(exist_ok=True)

    rows = []
    for acc, lineage in REFS.items():
        src_fa = REF_FASTA_DIR / f"{acc}.fa"
        src_name, seq = read_fasta(src_fa)
        ref_fa = ref_dir / f"{acc}.fa"
        write_fasta(ref_fa, acc, seq)
        index = ref_dir / acc
        if not Path(str(index) + ".1.bt2").exists():
            run([str(BOWTIE2_BUILD), str(ref_fa), str(index)], OUT / f"build_{acc}.log")

        sam = bam_dir / f"SH19.{acc}.sam"
        bam = bam_dir / f"SH19.{acc}.bam"
        run(
            [
                str(BOWTIE2_ALIGN),
                "--wrapper",
                "basic-0",
                "--very-sensitive-local",
                "--seed",
                "42",
                "-p",
                "4",
                "-x",
                str(index),
                "-1",
                str(R1),
                "-2",
                str(R2),
                "-U",
                str(RU),
                "-S",
                str(sam),
            ],
            OUT / f"map_{acc}.log",
        )
        run([str(SAMTOOLS), "view", "-b", "-o", str(bam), str(sam)])
        sorted_bam = bam_dir / f"SH19.{acc}.sort.bam"
        run([str(SAMTOOLS), "sort", "-o", str(sorted_bam), str(bam)])
        run([str(SAMTOOLS), "index", str(sorted_bam)])
        flagstat = subprocess.run(
            [str(SAMTOOLS), "flagstat", str(sorted_bam)],
            capture_output=True,
            text=True,
            check=True,
        )
        (OUT / f"flagstat_{acc}.txt").write_text(flagstat.stdout, encoding="utf-8")
        cons, stats = call_consensus(seq, sorted_bam, ref_fa)
        if "N" not in cons:
            raise RuntimeError(f"{acc} consensus has no N")
        if cons == seq:
            raise RuntimeError(f"{acc} consensus equals reference")
        write_fasta(cons_dir / f"SH19.{acc}.4x.fa", f"SH19_{acc}", cons)
        mapped_line = [ln for ln in flagstat.stdout.splitlines() if "mapped (" in ln][0]
        rows.append(
            {
                "reference": acc,
                "lineage": lineage,
                "source_header": src_name,
                "mapped_summary": mapped_line,
                **{k: (f"{v:.2f}" if isinstance(v, float) else v) for k, v in stats.items()},
            }
        )
        print(acc, stats, mapped_line, flush=True)
        sam.unlink(missing_ok=True)
        bam.unlink(missing_ok=True)

    with (OUT / "SH19_remap_qc.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print("DONE", OUT, flush=True)


if __name__ == "__main__":
    main()
