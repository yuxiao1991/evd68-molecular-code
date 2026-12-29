#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Figure 3 phylogeny program.

This program builds the maximum-likelihood tree used for Figure 3.
The submitted Figure 3 is the time tree drawn by date_figure3_timetree.py.
Local absolute paths and laboratory sample barcodes have been replaced
with English placeholders in angle brackets. Replace those placeholders
with local paths before any rerun. Sequence files are not included.

Placeholder meanings:
  <COMPANY_BAM_ROOT>
      Folder of company BAM files. Each mapping reference has its own
      subfolder, for example <COMPANY_BAM_ROOT>/MH341716.1/.
  <SH*_LAB_SAMPLE_ID>
      Laboratory sample barcode for that paper ID. Omitted here.
  <BACKGROUND_REFERENCE_FASTA_DIR>
      Folder of the 65 background genome FASTA files.
  <SAMTOOLS_1.23.1>, <MAFFT_7.526>, <IQTREE_3.0.1>, <RSCRIPT_4.3.1>
      Executables used for the completed analysis.

SH19 is read from a remapped consensus prepared before this program.
Run remap_sh19.py first. Figure 3 uses the MH341716.1 remapped consensus.
"""

from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = REPO_ROOT / "output" / "figure3"
BAM_ROOT = Path("<COMPANY_BAM_ROOT>")
REF_DIR = Path("<BACKGROUND_REFERENCE_FASTA_DIR>")
SAMTOOLS = Path("<SAMTOOLS_1.23.1>")
MAFFT = Path("<MAFFT_7.526>")
IQTREE = Path("<IQTREE_3.0.1>")
RSCRIPT = Path("<RSCRIPT_4.3.1>")
PLOT_SCRIPT = Path(__file__).resolve().parent / "plot_figure3_rectangular.R"
META_CSV = REPO_ROOT / "data" / "reference_metadata.csv"
SH19_REMAP_DIR = REPO_ROOT / "output" / "SH19_remap"

MIN_BASEQ = 20
MIN_DEPTH = 4
WRAP = 70
GAP_TRIM_FRAC = 0.50

SAMPLES = [
    {
        "paper_id": "SH5",
        "bam": BAM_ROOT / "MH341716.1" / "<SH5_LAB_SAMPLE_ID>.sort.bam",
        "mapping_reference": "MH341716.1",
        "status": "Symptomatic",
        "month": "2024-05",
        "cov4": 77.20,
    },
    {
        "paper_id": "SH11",
        "bam": BAM_ROOT / "PQ895337.1" / "<SH11_LAB_SAMPLE_ID>.sort.bam",
        "mapping_reference": "PQ895337.1",
        "status": "Symptomatic",
        "month": "2024-11",
        "cov4": 91.98,
    },
    {
        "paper_id": "SH17",
        "bam": BAM_ROOT / "PQ895337.1" / "<SH17_LAB_SAMPLE_ID>.sort.bam",
        "mapping_reference": "PQ895337.1",
        "status": "Symptomatic",
        "month": "2024-07",
        "cov4": 88.07,
    },
    {
        "paper_id": "SH19",
        "bam": BAM_ROOT / "MH341716.1" / "<SH19_LAB_SAMPLE_ID>.sort.bam",
        "mapping_reference": "MH341716.1",
        "status": "Symptomatic",
        "month": "2024-05",
        "cov4": 72.70,
        "remap_consensus": "SH19_remap/consensus_4x/SH19.MH341716.1.4x.fa",
        "remap_note": "Bowtie2 remap to B3 MH341716.1; company BAM was mapped to PQ895337.1",
    },
    {
        "paper_id": "SH24",
        "bam": BAM_ROOT / "PQ895337.1" / "<SH24_LAB_SAMPLE_ID>.sort.bam",
        "mapping_reference": "PQ895337.1",
        "status": "Symptomatic",
        "month": "2024-10",
        "cov4": 78.84,
    },
    {
        "paper_id": "SH26",
        "bam": BAM_ROOT / "PQ895337.1" / "<SH26_LAB_SAMPLE_ID>.sort.bam",
        "mapping_reference": "PQ895337.1",
        "status": "Symptomatic",
        "month": "2024-07",
        "cov4": 93.30,
    },
    {
        "paper_id": "SH29",
        "bam": BAM_ROOT / "MH341716.1" / "<SH29_LAB_SAMPLE_ID>.sort.bam",
        "mapping_reference": "MH341716.1",
        "status": "Asymptomatic",
        "month": "2024-06",
        "cov4": 71.47,
    },
]


def wrap_seq(seq: str, width: int = WRAP) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    name = None
    chunks: list[str] = []
    with path.open(encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper().replace("U", "T")))
                name = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks).upper().replace("U", "T")))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="ascii", newline="\n") as handle:
        for name, seq in records:
            handle.write(f">{name}\n{wrap_seq(seq)}\n")


def accession_from_header(header: str) -> str:
    token = header.split()[0]
    return token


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
            indel_len = int("".join(num) or "0")
            i += indel_len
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


def call_consensus(ref_seq: str, pileup_rows: list[tuple[int, str, str, str]]) -> str:
    consensus = []
    for pos, ref_base, bases, quals in pileup_rows:
        if bases == "*":
            consensus.append("N")
            continue
        cov, counts = parse_pileup_bases(bases, quals)
        matches = counts.pop(".", 0)
        rb = ref_base.upper()
        if rb in counts:
            counts[rb] += matches
        total = sum(counts.values())
        # Scheme A: positions with depth < 4x are masked as N. No reference fill.
        if cov < MIN_DEPTH or total < MIN_DEPTH:
            consensus.append("N")
            continue
        major_base, major_n = max(counts.items(), key=lambda item: item[1])
        n_best = sum(1 for v in counts.values() if v == major_n)
        if n_best > 1:
            consensus.append("N")
        else:
            consensus.append(major_base)
    if len(consensus) != len(ref_seq):
        raise RuntimeError(
            f"Consensus length {len(consensus)} != reference length {len(ref_seq)}"
        )
    return "".join(consensus)


def run_mpileup(bam_path: Path, ref_path: Path) -> list[tuple[int, str, str, str]]:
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
        "--ff",
        "UNMAP,SECONDARY,QCFAIL,SUPPLEMENTARY",
        "-f",
        str(ref_path),
        str(bam_path),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"mpileup failed for {bam_path.name}: {proc.stderr.strip()}")
    rows = []
    for line in proc.stdout.splitlines():
        if not line or line.startswith("["):
            continue
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        rows.append((int(parts[1]), parts[2], parts[4], parts[5]))
    return rows


def seq_stats(seq: str) -> dict:
    seq = seq.upper()
    length = len(seq)
    n_count = seq.count("N") + seq.count("-")
    non_n = length - n_count
    return {
        "sequence_length": length,
        "nonN_bases": non_n,
        "N_percent": 100.0 * n_count / length if length else 0.0,
    }


def alignment_stats(records: list[tuple[str, str]]) -> dict:
    aln_len = len(records[0][1])
    conserved = 0
    variable = 0
    effective = 0
    gap_or_n_cols = 0
    for i in range(aln_len):
        bases = []
        missing = 0
        for _, seq in records:
            b = seq[i].upper()
            if b in "-N?.":
                missing += 1
            else:
                bases.append(b)
        if missing == len(records):
            gap_or_n_cols += 1
            continue
        if len(bases) >= 2:
            effective += 1
            if len(set(bases)) == 1:
                conserved += 1
            else:
                variable += 1
        else:
            gap_or_n_cols += 1
    return {
        "alignment_length": aln_len,
        "effective_sites": effective,
        "conserved_sites": conserved,
        "variable_sites": variable,
        "all_gap_or_single_base_columns": gap_or_n_cols,
    }


def trim_alignment(records: list[tuple[str, str]], gap_frac: float) -> tuple[list[tuple[str, str]], dict]:
    aln_len = len(records[0][1])
    nseq = len(records)
    gap_rates = []
    for i in range(aln_len):
        gaps = sum(1 for _, seq in records if seq[i] in "-?.")
        gap_rates.append(gaps / nseq)
    left = 0
    while left < aln_len and gap_rates[left] >= gap_frac:
        left += 1
    right = aln_len - 1
    while right >= left and gap_rates[right] >= gap_frac:
        right -= 1
    # also drop fully gapped internal columns
    keep = []
    dropped_internal = 0
    for i in range(left, right + 1):
        if gap_rates[i] >= 1.0:
            dropped_internal += 1
            continue
        keep.append(i)
    trimmed = [(name, "".join(seq[i] for i in keep)) for name, seq in records]
    info = {
        "raw_alignment_length": aln_len,
        "trim_left_cols": left,
        "trim_right_cols": aln_len - 1 - right,
        "dropped_all_gap_internal_cols": dropped_internal,
        "trimmed_alignment_length": len(keep),
        "gap_trim_threshold": gap_frac,
    }
    return trimmed, info


def run_cmd(cmd: list[str], log_path: Path, stdout_path: Path | None = None) -> None:
    print("RUN", " ".join(cmd), flush=True)
    with log_path.open("w", encoding="utf-8", errors="replace") as log:
        if stdout_path is None:
            proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=False)
        else:
            with stdout_path.open("w", encoding="utf-8", newline="\n") as out:
                proc = subprocess.run(cmd, stdout=out, stderr=log, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed ({proc.returncode}): {' '.join(cmd)}")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cons_dir = OUT_DIR / "consensus_4x"
    cons_dir.mkdir(exist_ok=True)

    sample_records = []
    qc_rows = []

    print("=== Generate 4x N-masked consensus ===", flush=True)
    for item in SAMPLES:
        print(f"  {item['paper_id']} vs {item['mapping_reference']}", flush=True)
        existing = cons_dir / f"{item['paper_id']}.consensus.4x.fa"
        if item.get("remap_consensus"):
            remap_path = SH19_REMAP_DIR / "consensus_4x" / "SH19.MH341716.1.4x.fa"
            header, consensus = read_fasta(remap_path)[0]
            ref_seq = read_fasta(SH19_REMAP_DIR / "references" / f"{item['mapping_reference']}.fa")[0][1]
            print(f"    using remapped consensus {remap_path.name}: {item.get('remap_note', '')}", flush=True)
        elif existing.exists():
            header, consensus = read_fasta(existing)[0]
            ref_seq = consensus + "X"
            print(f"    reuse existing consensus {existing.name}", flush=True)
        else:
            bam = item["bam"]
            ref = BAM_ROOT / item["mapping_reference"] / "ref_genome.fa"
            ref_seq = read_fasta(ref)[0][1]
            rows = run_mpileup(bam, ref)
            consensus = call_consensus(ref_seq, rows)
        if "N" not in consensus:
            raise RuntimeError(f"{item['paper_id']} consensus has no N; refusing possible reference fill")
        # Guard: consensus must not be identical to the mapping reference
        if consensus == ref_seq:
            raise RuntimeError(f"{item['paper_id']} consensus equals reference; refusing")
        header = item["paper_id"]
        write_fasta(cons_dir / f"{item['paper_id']}.consensus.4x.fa", [(header, consensus)])
        sample_records.append((header, consensus))
        stats = seq_stats(consensus)
        qc_rows.append(
            {
                "paper_id": item["paper_id"],
                "sequence_type": "study_sample",
                "mapping_reference": item["mapping_reference"],
                "symptom_status": item["status"],
                "collection_month": item["month"],
                "genome_coverage_4x_pct": f"{item['cov4']:.2f}",
                **{k: (f"{v:.2f}" if isinstance(v, float) else v) for k, v in stats.items()},
            }
        )

    print("=== Load background references ===", flush=True)
    meta = {}
    with META_CSV.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            meta[row["Sequence_ID"]] = row

    ref_records = []
    found = set()
    for fasta in sorted(REF_DIR.glob("*.fasta")):
        recs = read_fasta(fasta)
        if not recs:
            continue
        header, seq = recs[0]
        acc = accession_from_header(header)
        if acc not in meta:
            # try filename stem
            stem = fasta.name.replace(".fasta", "")
            if stem in meta:
                acc = stem
            elif stem + ".1" in meta:
                acc = stem + ".1"
        if acc not in meta:
            raise RuntimeError(f"Reference {fasta.name} accession {acc} not in metadata")
        found.add(acc)
        ref_records.append((acc, seq))
        stats = seq_stats(seq)
        qc_rows.append(
            {
                "paper_id": acc,
                "sequence_type": "background_reference",
                "mapping_reference": "",
                "symptom_status": "",
                "collection_month": "",
                "genome_coverage_4x_pct": "",
                **{k: (f"{v:.2f}" if isinstance(v, float) else v) for k, v in stats.items()},
            }
        )
    missing = sorted(set(meta) - found)
    if missing:
        raise RuntimeError(f"Missing reference FASTA for: {missing}")

    combined = sample_records + ref_records
    combined_fa = OUT_DIR / "evd68_7samples_plus_refs.fasta"
    write_fasta(combined_fa, combined)

    qc_path = OUT_DIR / "qc_alignment_summary.csv"
    qc_fields = [
        "paper_id",
        "sequence_type",
        "mapping_reference",
        "symptom_status",
        "collection_month",
        "genome_coverage_4x_pct",
        "sequence_length",
        "nonN_bases",
        "N_percent",
    ]
    with qc_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=qc_fields)
        writer.writeheader()
        writer.writerows(qc_rows)

    print("=== MAFFT ===", flush=True)
    aligned_fa = OUT_DIR / "evd68_aligned.fasta"
    run_cmd(
        [
            str(MAFFT),
            "--auto",
            "--thread",
            "-1",
            "--adjustdirectionaccurately",
            str(combined_fa),
        ],
        OUT_DIR / "mafft.log",
        aligned_fa,
    )
    # Windows mafft.bat can print launcher messages to stdout; keep FASTA only.
    raw_aln = aligned_fa.read_text(encoding="utf-8", errors="replace").splitlines()
    fasta_lines = []
    started = False
    for line in raw_aln:
        if line.startswith(">"):
            started = True
        if started:
            fasta_lines.append(line)
    aligned_fa.write_text("\n".join(fasta_lines) + "\n", encoding="ascii")
    aligned = read_fasta(aligned_fa)
    if len(aligned) != len(combined):
        raise RuntimeError("MAFFT output sequence count mismatch")

    trimmed, trim_info = trim_alignment(aligned, GAP_TRIM_FRAC)
    trimmed_fa = OUT_DIR / "evd68_aligned_trimmed.fasta"
    write_fasta(trimmed_fa, trimmed)
    raw_stats = alignment_stats(aligned)
    trim_stats = alignment_stats(trimmed)

    log_path = OUT_DIR / "alignment_qc_log.txt"
    with log_path.open("w", encoding="utf-8") as handle:
        handle.write("MAFFT: --auto --thread -1 --adjustdirectionaccurately\n")
        handle.write(f"Input sequences: {len(combined)} (7 study + {len(ref_records)} references)\n")
        handle.write(f"Raw alignment length: {raw_stats['alignment_length']}\n")
        handle.write(f"Raw effective sites: {raw_stats['effective_sites']}\n")
        handle.write(f"Raw conserved sites: {raw_stats['conserved_sites']}\n")
        handle.write(f"Raw variable sites: {raw_stats['variable_sites']}\n")
        handle.write(
            f"Trim rule: remove terminal columns with gap fraction >= {GAP_TRIM_FRAC:.2f} "
            "and internal all-gap columns\n"
        )
        for k, v in trim_info.items():
            handle.write(f"{k}: {v}\n")
        handle.write(f"Trimmed alignment length: {trim_stats['alignment_length']}\n")
        handle.write(f"Trimmed effective sites: {trim_stats['effective_sites']}\n")
        handle.write(f"Trimmed conserved sites: {trim_stats['conserved_sites']}\n")
        handle.write(f"Trimmed variable sites: {trim_stats['variable_sites']}\n")
        handle.write("Consensus masking: depth < 4x written as N; no reference fill or imputation.\n")
        handle.write("Outgroup for rooting: AY426531.1 Fermon\n")

    print("=== IQ-TREE ===", flush=True)
    prefix = OUT_DIR / "evd68_7samples_ml"
    run_cmd(
        [
            str(IQTREE),
            "-s",
            str(trimmed_fa),
            "-m",
            "MFP",
            "-B",
            "1000",
            "--alrt",
            "1000",
            "-T",
            "AUTO",
            "-o",
            "AY426531.1",
            "--prefix",
            str(prefix),
            "--redo",
        ],
        OUT_DIR / "iqtree_run.log",
    )

    print("=== Figure 3 ===", flush=True)
    (OUT_DIR / "reference_metadata.csv").write_text(
        META_CSV.read_text(encoding="utf-8"), encoding="utf-8"
    )
    run_cmd(
        [str(RSCRIPT), str(PLOT_SCRIPT), str(OUT_DIR)],
        OUT_DIR / "plot_figure3.log",
    )
    print("DONE", OUT_DIR, flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR", exc, file=sys.stderr)
        raise
