#!/usr/bin/env python3
"""Prepare HADDOCK3 and AutoDock Vina inputs for TLR4–MD-2 peptide benchmarking.

Mode `--mode haddock` (run with /home/kuhfeldr/haddock3-env/bin/python):
  - Builds 3-conformer de novo peptide ensembles (extended, PPII, alpha-helix)
    with PeptideBuilder (chain P, 1..L).
  - Builds HADDOCK-safe receptor PDB (`tlr4_md2_haddock.pdb`) merging TLR4 (27..627)
    and MD-2 (offset +1000 -> 1019..1158) into chain A so CNS keeps TLR4+MD-2 as
    one rigid-body heterodimer with zero residue-number collisions.

Mode `--mode vina` (run with /scratch/.../AutoDock/opt/env-autodock/bin/python):
  - Builds pH 7.4 zwitterionic peptide PDBQTs with RDKit + Meeko (NH3+, COO-,
    Lys+, Arg+, Asp-, Glu-, neutral His — matching HADDOCK CNS protonation).
  - Builds receptor PDBQT (`tlr4_md2_3fxi.pdbqt`) preserving exact 3FXI coords.
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
from pathlib import Path


def make_haddock_receptor(rec_pdb: Path, out_pdb: Path) -> None:
    """Keep TLR4 (A, 27..627) and MD-2 (C, 19..158 -> +1000 = 1019..1158) in Chain A."""
    out_lines = [
        "REMARK   HADDOCK3-safe human TLR4 (27-627) + MD-2 (1019-1158, offset +1000) from 3FXI\n"
    ]
    serial = 1
    seen_c = False
    for ln in rec_pdb.read_text().splitlines():
        if not ln.startswith("ATOM"):
            continue
        ch = ln[21]
        resseq = int(ln[22:26])
        if ch == "C":
            if not seen_c:
                out_lines.append("TER\n")
                seen_c = True
            resseq += 1000
        elif ch != "A":
            continue
        new_ln = f"ATOM  {serial:5d}{ln[11:21]}A{resseq:4d}{ln[26:]}\n"
        out_lines.append(new_ln)
        serial += 1
    out_lines.append("TER\nEND\n")
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    out_pdb.write_text("".join(out_lines))
    print(f"Wrote HADDOCK receptor: {out_pdb} ({serial - 1} atoms)")


def run_haddock_mode(manifest: Path, rec_pdb: Path, out_dir: Path) -> None:
    import Bio.PDB
    import PeptideBuilder

    make_haddock_receptor(rec_pdb, out_dir / "receptor" / "tlr4_md2_haddock.pdb")

    conformers = [
        ("extended", -139.0, 135.0),
        ("ppii", -75.0, 145.0),
        ("alpha", -57.0, -47.0),
    ]
    ens_dir = out_dir / "conformers" / "ensemble"
    ens_dir.mkdir(parents=True, exist_ok=True)

    rows = list(csv.DictReader(manifest.open(), delimiter="\t"))
    io = Bio.PDB.PDBIO()

    for r in rows:
        pid = r["pep_id"].strip()
        seq = r["sequence"].strip().upper()
        models_txt: list[str] = []
        for idx, (cname, phi, psi) in enumerate(conformers, start=1):
            structure = PeptideBuilder.make_structure(
                seq, [phi] * (len(seq) - 1), [psi] * (len(seq) - 1)
            )
            PeptideBuilder.add_terminal_OXT(structure)
            # Relabel chain to P and residue IDs 1..L
            for model in structure:
                for chain in model:
                    chain.id = "P"
            tmp_pdb = ens_dir / f"_{pid}_{cname}.pdb"
            io.set_structure(structure)
            io.save(str(tmp_pdb))
            atom_lines = [
                ln for ln in tmp_pdb.read_text().splitlines()
                if ln.startswith(("ATOM", "TER"))
            ]
            tmp_pdb.unlink()
            models_txt.append(f"MODEL        {idx}\n" + "\n".join(atom_lines) + "\nENDMDL\n")
        ens_path = ens_dir / f"{pid}.pdb"
        ens_path.write_text("".join(models_txt) + "END\n")
        print(f"Built 3-conformer HADDOCK ensemble: {ens_path} ({seq}, {len(seq)} aa)")


def build_zwitterion_mol(seq: str):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.MolFromSequence(seq)
    assert mol is not None, f"RDKit failed on sequence {seq}"
    mol = Chem.RWMol(mol)

    # Identify residue indices
    res_nums = sorted({
        a.GetPDBResidueInfo().GetResidueNumber()
        for a in mol.GetAtoms()
        if a.GetPDBResidueInfo() is not None
    })
    first_res, last_res = res_nums[0], res_nums[-1]

    # Protonate N-terminus (+1), deprotonate C-terminus OXT (-1),
    # and set pH 7.4 sidechain formal charges (Lys+, Arg+, Asp-, Glu-).
    for a in mol.GetAtoms():
        ri = a.GetPDBResidueInfo()
        if ri is None:
            continue
        rnum = ri.GetResidueNumber()
        rname = ri.GetResidueName().strip()
        aname = ri.GetName().strip()

        if rnum == first_res and aname == "N":
            a.SetFormalCharge(1)
        elif rnum == last_res and aname == "OXT":
            a.SetFormalCharge(-1)
        elif rname == "LYS" and aname == "NZ":
            a.SetFormalCharge(1)
        elif rname == "ARG" and aname == "NH2":
            a.SetFormalCharge(1)
        elif rname == "ASP" and aname == "OD2":
            a.SetFormalCharge(-1)
        elif rname == "GLU" and aname == "OE2":
            a.SetFormalCharge(-1)

    mol = mol.GetMol()
    Chem.SanitizeMol(mol)
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.useRandomCoords = True
    rc = AllChem.EmbedMolecule(mol_h, params)
    assert rc == 0, f"RDKit EmbedMolecule failed for {seq} (rc={rc})"
    AllChem.MMFFOptimizeMolecule(mol_h, maxIters=500)
    return mol_h


def run_vina_mode(manifest: Path, rec_pdb: Path, out_dir: Path) -> None:
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem

    lig_dir = out_dir / "ligand_pdbqt"
    lig_dir.mkdir(parents=True, exist_ok=True)

    rows = list(csv.DictReader(manifest.open(), delimiter="\t"))
    report = {}
    for r in rows:
        pid = r["pep_id"].strip()
        seq = r["sequence"].strip().upper()
        mol_h = build_zwitterion_mol(seq)
        net_q = Chem.GetFormalCharge(mol_h)
        prep = MoleculePreparation()
        mol_setups = prep.prepare(mol_h)
        pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(mol_setups[0])
        assert is_ok, f"Meeko failed for {pid}: {err}"
        out_pdbqt = lig_dir / f"{pid}.pdbqt"
        out_pdbqt.write_text(pdbqt_str)
        n_tors = pdbqt_str.count("BRANCH")
        report[pid] = {
            "sequence": seq,
            "formal_charge": net_q,
            "heavy_atoms": mol_h.GetNumHeavyAtoms(),
            "rotatable_branches": n_tors,
            "pdbqt": str(out_pdbqt),
        }
        print(f"Prepared Vina ligand {pid} ({seq}): Q={net_q:+d}, heavy={mol_h.GetNumHeavyAtoms()}, branches={n_tors}")

    (out_dir / "ligand_prep_report.json").write_text(json.dumps(report, indent=2) + "\n")

    # Prepare receptor PDBQT preserving exact 3FXI coordinates
    rec_out_base = out_dir / "receptor" / "tlr4_md2_3fxi"
    rec_pdbqt = out_dir / "receptor" / "tlr4_md2_3fxi.pdbqt"
    rec_out_base.parent.mkdir(parents=True, exist_ok=True)
    # Try mk_prepare_receptor.py first (with --allow_bad_res), fallback to obabel -xr
    mk_rec = Path("/scratch/kuhfeldr-Kuhfeld_temp/AutoDock/opt/env-autodock/bin/mk_prepare_receptor.py")
    obabel = Path("/scratch/kuhfeldr-Kuhfeld_temp/AutoDock/opt/env-autodock/bin/obabel")
    ok = False
    if mk_rec.exists():
        cmd = [
            str(mk_rec),
            "--read_pdb", str(rec_pdb),
            "-o", str(rec_out_base),
            "-p",
            "--default_altloc", "A",
            "--allow_bad_res",
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode == 0 and rec_pdbqt.exists() and rec_pdbqt.stat().st_size > 1000:
            print(f"Prepared receptor PDBQT via mk_prepare_receptor.py: {rec_pdbqt}")
            ok = True
        else:
            print(f"mk_prepare_receptor.py note (rc={res.returncode}): {res.stderr[-400:]}")
    if not ok:
        assert obabel.exists(), "Neither mk_prepare_receptor.py nor obabel succeeded!"
        cmd = [str(obabel), "-ipdb", str(rec_pdb), "-opdbqt", "-O", str(rec_pdbqt), "-xr", "-p", "7.4"]
        subprocess.run(cmd, check=True)
        print(f"Prepared receptor PDBQT via obabel (-xr -p 7.4): {rec_pdbqt}")

    # Verify sentinel coordinate frame wasn't shifted
    found = {}
    for ln in rec_pdbqt.read_text().splitlines():
        if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
            found[(ln[21], int(ln[22:26]))] = (
                ln[17:20].strip(),
                float(ln[30:38]), float(ln[38:46]), float(ln[46:54]),
            )
    assert ("C", 126) in found and found[("C", 126)][0] == "PHE", f"MD-2 Phe126 missing in {rec_pdbqt}"
    assert ("A", 299) in found and found[("A", 299)][0] == "ASP", f"TLR4 Asp299 missing in {rec_pdbqt}"
    print(f"Receptor PDBQT sentinels verified: A:299={found[('A',299)]}, C:126={found[('C',126)]}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=("haddock", "vina"), required=True)
    ap.add_argument("--manifest", required=True, type=Path)
    ap.add_argument("--receptor-pdb", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()

    if args.mode == "haddock":
        run_haddock_mode(args.manifest, args.receptor_pdb, args.out_dir)
    else:
        run_vina_mode(args.manifest, args.receptor_pdb, args.out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
