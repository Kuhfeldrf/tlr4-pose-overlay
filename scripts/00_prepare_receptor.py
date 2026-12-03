#!/usr/bin/env python3
"""Prepare canonical human TLR4–MD-2 receptor assets from official RCSB 3FXI.cif.

Extracts the functional monomeric ligand-binding heterodimer:
  - Chain A: human TLR4 ectodomain (auth 27..627, 601 aa, zero chain breaks)
  - Chain C: human MD-2 / LY96    (auth 19..158, 140 aa, zero chain breaks)
  - Crystallographic E. coli LPS Ra atoms near Chain C (reference pocket only)

Preserves exact 3FXI crystallographic coordinates and auth_seq_id numbering,
verifies sentinel residues, derives the LPS-centered AutoDock Vina box, and
writes SHA256SUMS.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

NON_LIGAND_HETS = {"HOH", "NAG", "BMA", "MAN", "FUC", "SO4", "CL", "NA", "GOL"}

SENTINELS = {
    ("A", 264): "ARG",  # TLR4 phosphate-coordinating basic residue
    ("A", 299): "ASP",  # TLR4 wild-type (D299G polymorphism site)
    ("A", 388): "LYS",  # TLR4 dimer/phosphate interface
    ("A", 441): "SER",  # TLR4 secondary interface
    ("C", 90): "ARG",   # MD-2 LPS phosphate salt bridge
    ("C", 102): "TYR",  # MD-2 hydrophobic pocket rim
    ("C", 119): "PHE",  # MD-2 pocket interior
    ("C", 122): "LYS",  # MD-2 LPS phosphate salt bridge
    ("C", 126): "PHE",  # MD-2 agonist switch loop
    ("C", 133): "CYS",  # MD-2 deep hydrophobic pocket interior
}


def parse_cif_atoms(cif_path: Path):
    cols: list[str] = []
    atoms: list[dict[str, str]] = []
    het_atoms: list[dict[str, str]] = []
    in_atom = False
    with cif_path.open() as fh:
        for raw in fh:
            s = raw.strip()
            if s.startswith("_atom_site."):
                in_atom = True
                cols.append(s.split(".", 1)[1])
            elif in_atom and (s.startswith("ATOM ") or s.startswith("HETATM ")):
                parts = s.split()
                if len(parts) < len(cols):
                    continue
                row = dict(zip(cols, parts))
                if row.get("pdbx_PDB_model_num", "1") != "1":
                    continue
                if row.get("label_alt_id", ".") not in (".", "A"):
                    continue
                if row["group_PDB"] == "ATOM":
                    atoms.append(row)
                elif row["label_comp_id"] not in NON_LIGAND_HETS:
                    het_atoms.append(row)
            elif in_atom and s.startswith("#"):
                in_atom = False
    return atoms, het_atoms


def format_pdb_line(serial: int, row: dict[str, str], chain_override: str | None = None) -> str:
    rec = row["group_PDB"].ljust(6)
    atom_name = row["label_atom_id"]
    if len(atom_name) < 4 and len(row["type_symbol"]) == 1:
        atom_fmt = f" {atom_name:<3s}"
    else:
        atom_fmt = f"{atom_name:<4s}"
    resname = row["label_comp_id"][:3].rjust(3)
    chain = (chain_override or row["auth_asym_id"])[0]
    resseq = int(row["auth_seq_id"])
    x = float(row["Cartn_x"])
    y = float(row["Cartn_y"])
    z = float(row["Cartn_z"])
    occ = float(row.get("occupancy", "1.0"))
    bfac = float(row.get("B_iso_or_equiv", "0.0"))
    elem = row["type_symbol"].rjust(2)
    return (
        f"{rec}{serial:5d} {atom_fmt} {resname} {chain}{resseq:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{bfac:6.2f}          {elem}  \n"
    )


def write_minimal_template_cif(out_path: Path, prot_rows: list[dict[str, str]]) -> None:
    """Write a clean mmCIF template for ColabFold containing only Chains A and C."""
    header = [
        "data_3fxi\n",
        "#\n",
        "_entry.id 3FXI\n",
        "_pdbx_database_status.recvd_initial_deposition_date 2009-01-20\n",
        "_pdbx_audit_revision_history.revision_date 2009-03-03\n",
        "#\n",
        "loop_\n",
        "_entity_poly_seq.entity_id\n",
        "_entity_poly_seq.num\n",
        "_entity_poly_seq.mon_id\n",
        "_entity_poly_seq.hetero\n",
    ]
    chain_res: dict[str, list[tuple[int, str]]] = defaultdict(list)
    seen = set()
    for r in prot_rows:
        key = (r["auth_asym_id"], int(r["auth_seq_id"]))
        if key not in seen:
            seen.add(key)
            chain_res[r["auth_asym_id"]].append((int(r["auth_seq_id"]), r["label_comp_id"]))

    seq_lines = []
    entity_map = {"A": "1", "C": "2"}
    res_index_map: dict[tuple[str, int], int] = {}
    for ch in ("A", "C"):
        for idx, (auth_id, comp) in enumerate(sorted(chain_res[ch]), start=1):
            res_index_map[(ch, auth_id)] = idx
            seq_lines.append(f"{entity_map[ch]} {idx} {comp} n\n")

    atom_header = [
        "#\n",
        "loop_\n",
        "_atom_site.group_PDB\n",
        "_atom_site.id\n",
        "_atom_site.type_symbol\n",
        "_atom_site.label_atom_id\n",
        "_atom_site.label_alt_id\n",
        "_atom_site.label_comp_id\n",
        "_atom_site.label_asym_id\n",
        "_atom_site.label_entity_id\n",
        "_atom_site.label_seq_id\n",
        "_atom_site.pdbx_PDB_ins_code\n",
        "_atom_site.Cartn_x\n",
        "_atom_site.Cartn_y\n",
        "_atom_site.Cartn_z\n",
        "_atom_site.occupancy\n",
        "_atom_site.B_iso_or_equiv\n",
        "_atom_site.auth_seq_id\n",
        "_atom_site.auth_comp_id\n",
        "_atom_site.auth_asym_id\n",
        "_atom_site.auth_atom_id\n",
        "_atom_site.pdbx_PDB_model_num\n",
    ]
    atom_lines = []
    for i, r in enumerate(prot_rows, start=1):
        ch = r["auth_asym_id"]
        auth_id = int(r["auth_seq_id"])
        lseq = res_index_map[(ch, auth_id)]
        ent = entity_map[ch]
        atom_lines.append(
            f"ATOM {i} {r['type_symbol']} {r['label_atom_id']} . {r['label_comp_id']} "
            f"{ch} {ent} {lseq} ? {r['Cartn_x']} {r['Cartn_y']} {r['Cartn_z']} "
            f"{r.get('occupancy','1.0')} {r.get('B_iso_or_equiv','0.0')} "
            f"{auth_id} {r['label_comp_id']} {ch} {r['label_atom_id']} 1\n"
        )
    out_path.write_text("".join(header + seq_lines + atom_header + atom_lines + ["#\n"]))


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cif", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--pad", type=float, default=6.0, help="Angstrom padding around LPS box")
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    atoms, het_atoms = parse_cif_atoms(args.cif)

    prot_rows = [a for a in atoms if a["auth_asym_id"] in ("A", "C")]
    ca_by_chain: dict[str, list[tuple[int, str, float, float, float]]] = defaultdict(list)
    for a in prot_rows:
        if a["label_atom_id"] == "CA":
            ca_by_chain[a["auth_asym_id"]].append((
                int(a["auth_seq_id"]),
                a["label_comp_id"],
                float(a["Cartn_x"]),
                float(a["Cartn_y"]),
                float(a["Cartn_z"]),
            ))

    # Validate zero chain breaks and sentinel residue identities
    sentinel_coords = {}
    seqs = {}
    for ch in ("A", "C"):
        res = sorted(ca_by_chain[ch])
        gaps = [(res[i][0], res[i + 1][0]) for i in range(len(res) - 1) if res[i + 1][0] - res[i][0] > 1]
        assert not gaps, f"Chain {ch} has chain breaks: {gaps}"
        seqs[ch] = "".join(AA3TO1[r[1]] for r in res)
        lookup = {r[0]: r for r in res}
        for (sc, sres), expected in SENTINELS.items():
            if sc == ch:
                assert sres in lookup, f"Sentinel {ch}:{sres} missing"
                got = lookup[sres][1]
                assert got == expected, f"Sentinel {ch}:{sres} is {got}, expected {expected}"
                sentinel_coords[f"{ch}:{sres}:{expected}"] = [
                    round(lookup[sres][2], 3),
                    round(lookup[sres][3], 3),
                    round(lookup[sres][4], 3),
                ]

    assert len(seqs["A"]) == 601, f"Expected 601 aa for TLR4 A, got {len(seqs['A'])}"
    assert len(seqs["C"]) == 140, f"Expected 140 aa for MD-2 C, got {len(seqs['C'])}"

    # Write clean receptor PDB (Chains A + C)
    rec_pdb = args.out_dir / "tlr4_md2_3fxi.pdb"
    with rec_pdb.open("w") as fh:
        fh.write("REMARK   Human TLR4 (chain A, 27-627) + MD-2 (chain C, 19-158) from PDB 3FXI\n")
        serial = 1
        prev_chain = None
        for r in prot_rows:
            if prev_chain is not None and r["auth_asym_id"] != prev_chain:
                fh.write("TER\n")
            fh.write(format_pdb_line(serial, r))
            serial += 1
            prev_chain = r["auth_asym_id"]
        fh.write("TER\nEND\n")

    # Write individual FASTAs
    (args.out_dir / "tlr4_chainA.fasta").write_text(f">3FXI_A_human_TLR4\n{seqs['A']}\n")
    (args.out_dir / "md2_chainC.fasta").write_text(f">3FXI_C_human_MD2\n{seqs['C']}\n")

    # Copy official mmCIF template for ColabFold (retains _chem_comp.id and full schema)
    import shutil
    shutil.copy2(args.cif, args.out_dir / "3fxi.cif")

    # Extract LPS Ra reference atoms bound in Chain C (MD-2) pocket
    c_pts = [(r[2], r[3], r[4]) for r in ca_by_chain["C"]]
    c_centroid = tuple(sum(p[i] for p in c_pts) / len(c_pts) for i in range(3))
    lps_rows = [
        h for h in het_atoms
        if math.dist((float(h["Cartn_x"]), float(h["Cartn_y"]), float(h["Cartn_z"])), c_centroid) < 22.0
        and h["label_comp_id"] != "MG"
    ]
    assert len(lps_rows) >= 100, f"Expected >=100 LPS atoms near MD-2 C, found {len(lps_rows)}"
    lps_pdb = args.out_dir / "lps_3fxi_ref.pdb"
    with lps_pdb.open("w") as fh:
        fh.write("REMARK   Crystallographic E. coli LPS Ra (3FXI) bound in MD-2 chain C pocket\n")
        for i, h in enumerate(lps_rows, start=1):
            fh.write(format_pdb_line(i, h, chain_override="L"))
        fh.write("END\n")

    xs = [float(h["Cartn_x"]) for h in lps_rows]
    ys = [float(h["Cartn_y"]) for h in lps_rows]
    zs = [float(h["Cartn_z"]) for h in lps_rows]
    pad = args.pad
    # Cap Vina box at 38 A per axis (plenty for 10-mer LF-10 + full MD-2 pocket + TLR4 interface)
    box = {
        "source_pdb": "3FXI",
        "chains": {"TLR4": "A (27-627, 601 aa)", "MD2": "C (19-158, 140 aa)"},
        "lps_atom_count": len(lps_rows),
        "lps_centroid": [round(sum(xs) / len(xs), 3), round(sum(ys) / len(ys), 3), round(sum(zs) / len(zs), 3)],
        "vina_box": {
            "center_x": round((min(xs) + max(xs)) / 2.0, 3),
            "center_y": round((min(ys) + max(ys)) / 2.0, 3),
            "center_z": round((min(zs) + max(zs)) / 2.0, 3),
            "size_x": round(min(38.0, (max(xs) - min(xs)) + 2 * pad), 2),
            "size_y": round(min(38.0, (max(ys) - min(ys)) + 2 * pad), 2),
            "size_z": round(min(38.0, (max(zs) - min(zs)) + 2 * pad), 2),
            "padding_angstrom": pad,
        },
        "sentinels_ca": sentinel_coords,
    }
    (args.out_dir / "pocket_box.json").write_text(json.dumps(box, indent=2) + "\n")

    # Write SHA256SUMS
    files = sorted(p for p in args.out_dir.iterdir() if p.is_file() and p.name != "SHA256SUMS")
    (args.out_dir / "SHA256SUMS").write_text(
        "".join(f"{sha256_of(p)}  {p.name}\n" for p in files)
    )
    print(f"Prepared TLR4-MD-2 receptor assets in {args.out_dir}")
    print(f"  TLR4 A: {len(seqs['A'])} aa | MD-2 C: {len(seqs['C'])} aa | LPS ref atoms: {len(lps_rows)}")
    print(f"  Vina box: {box['vina_box']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
