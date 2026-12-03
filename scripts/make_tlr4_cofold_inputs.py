#!/usr/bin/env python3
"""Assemble 3-chain heterotrimer co-folding inputs (TLR4 + MD-2 + peptide)
from precomputed TLR4 and MD-2 receptor MSAs.

Supports:
  - ColabFold / AlphaFold2-Multimer v3 (3-chain complex .a3m)
  - Protenix 2.0.0 (AF3-class JSON with per-chain unpairedMsaPath)
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def read_fasta_seq(path: Path) -> str:
    lines = [ln.strip() for ln in path.read_text().splitlines() if ln.strip() and not ln.startswith(">")]
    return "".join(lines)


def load_a3m(path: Path) -> tuple[str, list[tuple[str, str]]]:
    """Return (query_seq, list_of_(header, aligned_seq)) skipping comment lines."""
    records: list[tuple[str, str]] = []
    hdr: str | None = None
    buf: list[str] = []
    for raw in path.read_text().splitlines():
        if raw.startswith("#") or not raw.strip():
            continue
        if raw.startswith(">"):
            if hdr is not None:
                records.append((hdr, "".join(buf)))
            hdr = raw.strip()
            buf = []
        else:
            buf.append(raw.strip())
    if hdr is not None:
        records.append((hdr, "".join(buf)))
    assert records, f"Empty a3m: {path}"
    query_seq = "".join(c for c in records[0][1] if c.isupper())
    return query_seq, records[1:]


def aligned_len(s: str) -> int:
    return sum(1 for c in s if c.isupper() or c == "-")


def write_colabfold_3chain_a3m(
    out_path: Path,
    tlr4_seq: str,
    tlr4_rows: list[tuple[str, str]],
    md2_seq: str,
    md2_rows: list[tuple[str, str]],
    pep_seq: str,
) -> None:
    l1, l2, l3 = len(tlr4_seq), len(md2_seq), len(pep_seq)
    pad_t = "-" * l1
    pad_m = "-" * l2
    pad_p = "-" * l3
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as fh:
        fh.write(f"#{l1},{l2},{l3}\t1,1,1\n")
        fh.write(">101\t102\t103\n")
        fh.write(f"{tlr4_seq}{md2_seq}{pep_seq}\n")
        # Unpaired TLR4 MSA
        for hdr, seq in tlr4_rows:
            if aligned_len(seq) != l1:
                continue
            fh.write(f"{hdr}\n{seq}{pad_m}{pad_p}\n")
        # Unpaired MD-2 MSA
        for hdr, seq in md2_rows:
            if aligned_len(seq) != l2:
                continue
            fh.write(f"{hdr}\n{pad_t}{seq}{pad_p}\n")
        # Peptide single-sequence unpaired record
        fh.write(f">pep_query\n{pad_t}{pad_m}{pep_seq}\n")


def write_protenix_json(
    json_path: Path,
    pep_a3m_path: Path,
    name: str,
    tlr4_seq: str,
    tlr4_a3m: Path,
    md2_seq: str,
    md2_a3m: Path,
    pep_seq: str,
) -> None:
    json_path.parent.mkdir(parents=True, exist_ok=True)
    pep_a3m_path.write_text(f">101\n{pep_seq}\n")
    task = {
        "name": name,
        "sequences": [
            {
                "proteinChain": {
                    "sequence": tlr4_seq,
                    "count": 1,
                    "unpairedMsaPath": str(tlr4_a3m.resolve()),
                }
            },
            {
                "proteinChain": {
                    "sequence": md2_seq,
                    "count": 1,
                    "unpairedMsaPath": str(md2_a3m.resolve()),
                }
            },
            {
                "proteinChain": {
                    "sequence": pep_seq,
                    "count": 1,
                    "unpairedMsaPath": str(pep_a3m_path.resolve()),
                }
            },
        ],
    }
    json_path.write_text(json.dumps([task], indent=2) + "\n")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True, type=Path)
    ap.add_argument("--tlr4-fasta", required=True, type=Path)
    ap.add_argument("--md2-fasta", required=True, type=Path)
    ap.add_argument("--tlr4-a3m", required=True, type=Path)
    ap.add_argument("--md2-a3m", required=True, type=Path)
    ap.add_argument("--ids", default="", help="Comma-separated pep_ids (default: all)")
    ap.add_argument("--af2-out", type=Path)
    ap.add_argument("--protenix-out", type=Path)
    args = ap.parse_args()

    tlr4_ref = read_fasta_seq(args.tlr4_fasta)
    md2_ref = read_fasta_seq(args.md2_fasta)
    tlr4_q, tlr4_rows = load_a3m(args.tlr4_a3m)
    md2_q, md2_rows = load_a3m(args.md2_a3m)
    assert tlr4_q == tlr4_ref, "TLR4 a3m query does not match tlr4_chainA.fasta"
    assert md2_q == md2_ref, "MD-2 a3m query does not match md2_chainC.fasta"

    rows = list(csv.DictReader(args.manifest.open(), delimiter="\t"))
    if args.ids:
        want = {x.strip() for x in args.ids.split(",") if x.strip()}
        rows = [r for r in rows if r["pep_id"] in want]
    assert rows, "No peptides selected"

    for r in rows:
        pid = r["pep_id"].strip()
        seq = r["sequence"].strip().upper()
        if args.af2_out:
            write_colabfold_3chain_a3m(args.af2_out / f"{pid}.a3m", tlr4_ref, tlr4_rows, md2_ref, md2_rows, seq)
        if args.protenix_out:
            write_protenix_json(
                args.protenix_out / f"{pid}.json",
                args.protenix_out / f"{pid}.pep.a3m",
                pid, tlr4_ref, args.tlr4_a3m, md2_ref, args.md2_a3m, seq,
            )

    print(f"Built inputs for {len(rows)} peptides | TLR4 MSA={len(tlr4_rows)+1} | MD-2 MSA={len(md2_rows)+1}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
