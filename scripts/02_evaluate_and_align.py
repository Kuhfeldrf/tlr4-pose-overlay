#!/usr/bin/env python3
"""Align, score, and compare TLR4–MD-2 + LF10 poses across all 4 engines:
  1. AlphaFold2-Multimer v3 (ColabFold 1.6.3)
  2. Protenix 2.0.0 (AF3-class)
  3. HADDOCK3 (2025.11.0, blind ranair)
  4. AutoDock Vina (1.2.5, LPS pocket box)

Each method's representative pose is selected BLINDLY by its own native rank-1
score before any cross-method structural comparison. All complexes are Kabsch-
superposed onto the canonical 3FXI TLR4+MD-2 frame (Chains A + C, 741 CA atoms)
so every pose can be directly compared and rendered in 3Dmol.js.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import re
import tarfile
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "HID": "H", "HIE": "H", "HIP": "H", "HSD": "H", "HSE": "H",
}

# Canonical human MD-2 LPS-binding hydrophobic cavity & rim residues (3FXI chain C auth_seq_id)
MD2_POCKET_RES = {
    52, 54, 61, 63, 65, 76, 78, 80, 87, 90, 92, 94,
    102, 104, 117, 119, 120, 121, 122, 123, 124, 126, 131, 133, 135, 149, 151,
}

ANCHOR_RES = {
    "MD2_Phe126": ("C", 126),
    "MD2_Cys133": ("C", 133),
    "MD2_Arg90": ("C", 90),
    "MD2_Lys122": ("C", 122),
    "TLR4_Arg264": ("A", 264),
    "TLR4_Lys388": ("A", 388),
}


def read_text_maybe_gz(path: Path) -> str:
    if path.suffix == ".gz":
        with gzip.open(path, "rt", errors="replace") as fh:
            return fh.read()
    return path.read_text(errors="replace")


def parse_pdb_atoms(text: str, first_model_only: bool = True) -> list[dict[str, Any]]:
    atoms = []
    in_model = False
    for ln in text.splitlines():
        if ln.startswith("MODEL"):
            if in_model and first_model_only:
                break
            in_model = True
        elif ln.startswith("ENDMDL") and first_model_only and atoms:
            break
        elif ln.startswith(("ATOM  ", "HETATM")):
            elem = ln[76:78].strip() if len(ln) >= 78 else ""
            aname = ln[12:16].strip()
            if not elem:
                elem = re.sub(r"[^A-Za-z]", "", aname)[:1]
            # Skip hydrogens for heavy-atom metrics & clean PDB export
            if elem.upper() == "H" or aname.startswith("H") or (len(aname) > 1 and aname[0].isdigit() and aname[1] == "H"):
                continue
            atoms.append({
                "rec": ln[:6].strip(),
                "name": aname,
                "resname": ln[17:20].strip(),
                "chain": ln[21:22].strip() or "A",
                "resseq": int(ln[22:26]),
                "xyz": np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=float),
                "bfac": float(ln[60:66]) if len(ln) >= 66 and ln[60:66].strip() else 0.0,
                "elem": elem or "C",
            })
    return atoms


def parse_cif_atoms(text: str) -> list[dict[str, Any]]:
    cols: list[str] = []
    atoms: list[dict[str, Any]] = []
    in_atom = False
    for raw in text.splitlines():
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
            if row.get("label_alt_id", ".") not in (".", "A", "?"):
                continue
            elem = row.get("type_symbol", "C").upper()
            if elem == "H":
                continue
            chain = row.get("auth_asym_id") or row.get("label_asym_id") or "A"
            resseq_s = row.get("auth_seq_id") or row.get("label_seq_id") or "1"
            if resseq_s in (".", "?"):
                resseq_s = row.get("label_seq_id", "1")
            bfac_s = row.get("B_iso_or_equiv", "0.0")
            bfac = 0.0 if bfac_s in (".", "?") else float(bfac_s)
            atoms.append({
                "rec": row["group_PDB"],
                "name": row.get("label_atom_id", row.get("auth_atom_id", "CA")).strip('"'),
                "resname": row.get("label_comp_id", "UNK"),
                "chain": chain,
                "resseq": int(resseq_s),
                "xyz": np.array([float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])], dtype=float),
                "bfac": bfac,
                "elem": elem,
            })
        elif in_atom and s.startswith("#"):
            in_atom = False
    return atoms


def load_structure(path: Path) -> list[dict[str, Any]]:
    txt = read_text_maybe_gz(path)
    if path.name.endswith(".cif") or path.name.endswith(".cif.gz"):
        return parse_cif_atoms(txt)
    return parse_pdb_atoms(txt, first_model_only=True)


def kabsch(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (R, t) such that P @ R + t aligns P onto Q."""
    cp = P.mean(axis=0)
    cq = Q.mean(axis=0)
    P0 = P - cp
    Q0 = Q - cq
    H = P0.T @ Q0
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = U @ D @ Vt
    t = cq - cp @ R
    return R, t


def rmsd(A: np.ndarray, B: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum((A - B) ** 2, axis=1))))


def split_chains_ca(atoms: list[dict[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    by_ch: dict[str, dict[int, dict[str, Any]]] = defaultdict(dict)
    for a in atoms:
        if a["name"] == "CA" and a["rec"] == "ATOM":
            by_ch[a["chain"]][a["resseq"]] = a
    return {c: [v[k] for k in sorted(v)] for c, v in by_ch.items()}


def identify_chains(atoms: list[dict[str, Any]], pep_len: int) -> tuple[str, str, str]:
    """Identify (tlr4_chain, md2_chain, pep_chain) by residue count."""
    ca = split_chains_ca(atoms)
    tlr4_ch = md2_ch = pep_ch = None
    for ch, res in ca.items():
        n = len(res)
        if n > 500:
            tlr4_ch = ch
        elif 120 <= n <= 170:
            md2_ch = ch
        elif abs(n - pep_len) <= 1:
            pep_ch = ch
    assert tlr4_ch and md2_ch and pep_ch, f"Chain identification failed: { {c: len(v) for c, v in ca.items()} }"
    return tlr4_ch, md2_ch, pep_ch


def write_pdb(atoms: list[dict[str, Any]], out_path: Path, chain_override: str | None = None, header: str = "") -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    if header:
        lines.append(f"REMARK   {header}\n")
    for idx, a in enumerate(atoms, start=1):
        an = a["name"]
        an_fmt = f" {an:<3s}" if len(an) < 4 and len(a["elem"]) == 1 else f"{an:<4s}"
        ch = (chain_override or a["chain"])[0]
        x, y, z = a["xyz"]
        lines.append(
            f"ATOM  {idx:5d} {an_fmt} {a['resname']:>3s} {ch}{a['resseq']:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{a['bfac']:6.2f}          {a['elem']:>2s}  \n"
        )
    lines.append("TER\nEND\n")
    out_path.write_text("".join(lines))


def align_complex_to_3fxi(
    atoms: list[dict[str, Any]],
    ref_tlr4_ca: np.ndarray,
    ref_md2_ca: np.ndarray,
    pep_len: int,
    is_haddock: bool = False,
) -> tuple[list[dict[str, Any]], dict[str, float]]:
    """Superpose model receptor onto 3FXI (TLR4+MD-2) and return aligned peptide atoms + receptor RMSDs."""
    if is_haddock:
        ca_all = split_chains_ca(atoms)
        rec_ch = max(ca_all, key=lambda c: len(ca_all[c]))
        pep_ch = min(ca_all, key=lambda c: len(ca_all[c]))
        tlr4_ca = np.array([a["xyz"] for a in ca_all[rec_ch] if a["resseq"] < 900])
        md2_ca = np.array([a["xyz"] for a in ca_all[rec_ch] if a["resseq"] >= 1000])
        pep_atoms = [dict(a) for a in atoms if a["chain"] == pep_ch and a["rec"] == "ATOM"]
    else:
        t_ch, m_ch, p_ch = identify_chains(atoms, pep_len)
        ca_all = split_chains_ca(atoms)
        tlr4_ca = np.array([a["xyz"] for a in ca_all[t_ch]])
        md2_ca = np.array([a["xyz"] for a in ca_all[m_ch]])
        pep_atoms = [dict(a) for a in atoms if a["chain"] == p_ch and a["rec"] == "ATOM"]

    assert len(tlr4_ca) == len(ref_tlr4_ca), f"TLR4 CA mismatch: {len(tlr4_ca)} vs {len(ref_tlr4_ca)}"
    assert len(md2_ca) == len(ref_md2_ca), f"MD-2 CA mismatch: {len(md2_ca)} vs {len(ref_md2_ca)}"

    P = np.vstack([tlr4_ca, md2_ca])
    Q = np.vstack([ref_tlr4_ca, ref_md2_ca])
    R, t = kabsch(P, Q)

    tlr4_aln = tlr4_ca @ R + t
    md2_aln = md2_ca @ R + t
    for a in pep_atoms:
        a["xyz"] = a["xyz"] @ R + t
    # Normalize peptide resseq to 1..L
    res_ids = sorted({a["resseq"] for a in pep_atoms})
    rmap = {old: i + 1 for i, old in enumerate(res_ids)}
    for a in pep_atoms:
        a["resseq"] = rmap[a["resseq"]]
        a["chain"] = "P"

    metrics = {
        "receptor_ca_rmsd": round(rmsd(P @ R + t, Q), 3),
        "tlr4_ca_rmsd": round(rmsd(tlr4_aln, ref_tlr4_ca), 3),
        "md2_ca_rmsd": round(rmsd(md2_aln, ref_md2_ca), 3),
    }
    return pep_atoms, metrics


def analyze_pose_geometry(
    pep_atoms: list[dict[str, Any]],
    ref_rec_atoms: list[dict[str, Any]],
    lps_xyz: np.ndarray,
) -> dict[str, Any]:
    """Compute site localization, LPS pocket overlap, and anchor distances in the 3FXI frame."""
    p_xyz = np.array([a["xyz"] for a in pep_atoms])
    p_centroid = p_xyz.mean(axis=0)
    lps_centroid = lps_xyz.mean(axis=0)

    # Receptor subsets
    tlr4_xyz = np.array([a["xyz"] for a in ref_rec_atoms if a["chain"] == "A"])
    md2_xyz = np.array([a["xyz"] for a in ref_rec_atoms if a["chain"] == "C"])
    md2_poc_xyz = np.array([a["xyz"] for a in ref_rec_atoms if a["chain"] == "C" and a["resseq"] in MD2_POCKET_RES])

    def min_dist(A: np.ndarray, B: np.ndarray) -> float:
        d2 = np.sum((A[:, None, :] - B[None, :, :]) ** 2, axis=-1)
        return float(np.sqrt(d2.min()))

    def count_contacts_pep_atoms(A: np.ndarray, B: np.ndarray, cutoff: float = 4.5) -> int:
        d2 = np.sum((A[:, None, :] - B[None, :, :]) ** 2, axis=-1)
        return int(np.sum(np.sqrt(d2.min(axis=1)) <= cutoff))

    # Residue-level contact counts (< 4.5 A)
    rec_by_res: dict[tuple[str, int, str], list[np.ndarray]] = defaultdict(list)
    for a in ref_rec_atoms:
        rec_by_res[(a["chain"], a["resseq"], a["resname"])].append(a["xyz"])

    tlr4_res_contacts = []
    md2_res_contacts = []
    md2_pocket_res_contacts = []
    for (ch, rnum, rnm), coords in sorted(rec_by_res.items()):
        arr = np.array(coords)
        md = min_dist(p_xyz, arr)
        if md <= 4.5:
            tag = f"{rnm}{rnum}"
            if ch == "A":
                tlr4_res_contacts.append(tag)
            elif ch == "C":
                md2_res_contacts.append(tag)
                if rnum in MD2_POCKET_RES:
                    md2_pocket_res_contacts.append(tag)

    anchors = {}
    for label, (ch, rnum) in ANCHOR_RES.items():
        arr = np.array([a["xyz"] for a in ref_rec_atoms if a["chain"] == ch and a["resseq"] == rnum])
        anchors[label] = round(min_dist(p_xyz, arr), 2)

    # LPS overlap
    d_lps = np.sqrt(np.sum((p_xyz[:, None, :] - lps_xyz[None, :, :]) ** 2, axis=-1))
    lps_overlap_frac = float(np.mean(d_lps.min(axis=1) <= 4.5))
    lps_centroid_dist = float(np.linalg.norm(p_centroid - lps_centroid))

    # Classify primary binding site
    n_md2_poc = len(md2_pocket_res_contacts)
    n_md2 = len(md2_res_contacts)
    n_tlr4 = len(tlr4_res_contacts)
    if n_md2_poc >= 5 and lps_overlap_frac >= 0.40:
        site = "MD-2 LPS pocket"
    elif n_md2 >= 3 and n_tlr4 >= 3:
        site = "TLR4–MD-2 interface"
    elif n_md2 > n_tlr4 and n_md2 >= 2:
        site = "MD-2 surface"
    elif n_tlr4 >= 2:
        site = "TLR4 ectodomain"
    else:
        site = "Distal / weak contact"

    return {
        "site_class": site,
        "pep_centroid": [round(float(v), 2) for v in p_centroid],
        "lps_centroid_dist_A": round(lps_centroid_dist, 2),
        "lps_overlap_frac": round(lps_overlap_frac, 3),
        "min_dist_md2_pocket_A": round(min_dist(p_xyz, md2_poc_xyz), 2),
        "min_dist_md2_A": round(min_dist(p_xyz, md2_xyz), 2),
        "min_dist_tlr4_A": round(min_dist(p_xyz, tlr4_xyz), 2),
        "pep_atoms_in_md2_pocket": count_contacts_pep_atoms(p_xyz, md2_poc_xyz),
        "n_md2_pocket_res_contacts": n_md2_poc,
        "n_md2_res_contacts": n_md2,
        "n_tlr4_res_contacts": n_tlr4,
        "md2_contacts": md2_res_contacts[:15],
        "tlr4_contacts": tlr4_res_contacts[:15],
        "anchor_dist_A": anchors,
    }


def extract_ca_array(pep_atoms: list[dict[str, Any]]) -> np.ndarray | None:
    cas = [a for a in pep_atoms if a["name"] == "CA"]
    if not cas:
        return None
    cas.sort(key=lambda a: a["resseq"])
    return np.array([a["xyz"] for a in cas])


def parse_vina_top_pose(vina_dir: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Select rank-1 Vina pose blindly by lowest kcal/mol across seeds 1-3."""
    best_score = 1e9
    best_seed = None
    best_text = None
    seed_scores = {}
    all_seed_centroids = []

    for tag in ("seed1", "seed2", "seed3"):
        p = vina_dir / f"{tag}.pdbqt"
        if not p.exists():
            continue
        txt = p.read_text()
        m = re.search(r"REMARK VINA RESULT:\s+([-\d.]+)", txt)
        if not m:
            continue
        sc = float(m.group(1))
        seed_scores[tag] = sc
        atoms = parse_pdb_atoms(txt, first_model_only=True)
        if atoms:
            all_seed_centroids.append(np.mean([a["xyz"] for a in atoms], axis=0))
        if sc < best_score:
            best_score = sc
            best_seed = tag
            best_text = txt

    assert best_text is not None, f"No Vina results found in {vina_dir}"
    pep_atoms = parse_pdb_atoms(best_text, first_model_only=True)
    for a in pep_atoms:
        a["chain"] = "P"
    # Spread across seeds
    spread = 0.0
    if len(all_seed_centroids) >= 2:
        dists = [
            float(np.linalg.norm(all_seed_centroids[i] - all_seed_centroids[j]))
            for i in range(len(all_seed_centroids))
            for j in range(i + 1, len(all_seed_centroids))
        ]
        spread = round(float(np.median(dists)), 2)

    meta = {
        "native_score_name": "Vina affinity (kcal/mol)",
        "native_score": round(best_score, 3),
        "best_model": f"{best_seed}_mode1",
        "seed_top1_scores": seed_scores,
        "ensemble_count": len(seed_scores),
        "ensemble_centroid_spread_A": spread,
        "receptor_ca_rmsd": 0.0,
        "tlr4_ca_rmsd": 0.0,
        "md2_ca_rmsd": 0.0,
    }
    return pep_atoms, meta


def parse_haddock_top_pose(
    had_dir: Path,
    ref_tlr4_ca: np.ndarray,
    ref_md2_ca: np.ndarray,
    pep_len: int,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Extract emref models from tarball and select rank-1 by lowest HADDOCK score."""
    tar_path = had_dir / "emref_models.tar.gz"
    assert tar_path.exists(), f"Missing {tar_path}"

    scored: list[tuple[float, str, str, dict[str, float]]] = []
    with tarfile.open(tar_path, "r:gz") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            if not (member.name.endswith(".pdb") or member.name.endswith(".pdb.gz")):
                continue
            raw = tf.extractfile(member).read()
            txt = gzip.decompress(raw).decode("utf-8", errors="replace") if member.name.endswith(".gz") else raw.decode("utf-8", errors="replace")
            # Parse HADDOCK score & energy terms from REMARK header
            score_m = re.search(r"HADDOCK score:\s*([-\d.]+)", txt)
            evdw_m = re.search(r"vdw:\s*([-\d.]+)", txt)
            eelec_m = re.search(r"elec:\s*([-\d.]+)", txt)
            desolv_m = re.search(r"desolv:\s*([-\d.]+)", txt)
            bsa_m = re.search(r"BSA:\s*([-\d.]+)", txt)
            # Alternative CNS REMARK energies format if needed
            if score_m:
                sc = float(score_m.group(1))
            else:
                e_m = re.search(r"energies:\s*([-\d.eE+]+),\s*([-\d.eE+]+),\s*([-\d.eE+]+),\s*([-\d.eE+]+),\s*([-\d.eE+]+),\s*([-\d.eE+]+),\s*([-\d.eE+]+)", txt)
                d_m = re.search(r"Desolvation energy:\s*([-\d.eE+]+)", txt)
                if e_m and d_m:
                    evdw = float(e_m.group(6))
                    eelec = float(e_m.group(7))
                    edes = float(d_m.group(1))
                    sc = 1.0 * evdw + 0.2 * eelec + 1.0 * edes
                else:
                    continue
            terms = {}
            if evdw_m: terms["vdw"] = float(evdw_m.group(1))
            if eelec_m: terms["elec"] = float(eelec_m.group(1))
            if desolv_m: terms["desolv"] = float(desolv_m.group(1))
            if bsa_m: terms["bsa"] = float(bsa_m.group(1))
            scored.append((sc, Path(member.name).name, txt, terms))

    assert scored, f"No scored HADDOCK emref PDBs found in {tar_path}"
    scored.sort(key=lambda x: x[0])
    top_sc, top_name, top_txt, top_terms = scored[0]
    top_atoms = parse_pdb_atoms(top_txt, first_model_only=True)
    pep_atoms, rec_metrics = align_complex_to_3fxi(top_atoms, ref_tlr4_ca, ref_md2_ca, pep_len, is_haddock=True)

    # Top-10 ensemble spread
    top_ca = extract_ca_array(pep_atoms)
    spreads = []
    for _, _, txt, _ in scored[1:10]:
        pa, _ = align_complex_to_3fxi(parse_pdb_atoms(txt), ref_tlr4_ca, ref_md2_ca, pep_len, is_haddock=True)
        ca = extract_ca_array(pa)
        if top_ca is not None and ca is not None and len(ca) == len(top_ca):
            spreads.append(rmsd(ca, top_ca))

    meta = {
        "native_score_name": "HADDOCK score",
        "native_score": round(top_sc, 2),
        "best_model": top_name.replace(".gz", ""),
        "top10_score_range": [round(scored[0][0], 2), round(scored[min(9, len(scored)-1)][0], 2)],
        "energy_terms": top_terms,
        "ensemble_count": len(scored),
        "top10_ca_rmsd_to_top1_median_A": round(float(np.median(spreads)), 2) if spreads else None,
        **rec_metrics,
    }
    return pep_atoms, meta


def parse_af2_top_pose(
    af2_dir: Path,
    ref_tlr4_ca: np.ndarray,
    ref_md2_ca: np.ndarray,
    pep_len: int,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    pdbs = sorted(af2_dir.glob("*_unrelaxed_rank_*.pdb"))
    jsons = sorted(af2_dir.glob("*_scores_rank_*.json"))
    assert pdbs and jsons, f"Missing AF2 outputs in {af2_dir}"

    top_pdb = [p for p in pdbs if "_rank_001_" in p.name][0]
    top_js = [j for j in jsons if "_rank_001_" in j.name][0]
    d = json.loads(top_js.read_text())
    iptm = float(d.get("iptm", 0.0))
    ptm = float(d.get("ptm", 0.0))
    rank_score = 0.8 * iptm + 0.2 * ptm
    plddt = d.get("plddt", [])
    pep_plddt = float(np.mean(plddt[-pep_len:])) if len(plddt) >= pep_len else None

    pep_atoms, rec_metrics = align_complex_to_3fxi(load_structure(top_pdb), ref_tlr4_ca, ref_md2_ca, pep_len)
    top_ca = extract_ca_array(pep_atoms)

    spreads = []
    all_iptm = []
    for p, j in zip(pdbs, jsons):
        dj = json.loads(j.read_text())
        all_iptm.append(round(float(dj.get("iptm", 0.0)), 4))
        if p == top_pdb:
            continue
        pa, _ = align_complex_to_3fxi(load_structure(p), ref_tlr4_ca, ref_md2_ca, pep_len)
        ca = extract_ca_array(pa)
        if top_ca is not None and ca is not None and len(ca) == len(top_ca):
            spreads.append(rmsd(ca, top_ca))

    meta = {
        "native_score_name": "AF2 multimer (0.8*ipTM+0.2*pTM)",
        "native_score": round(rank_score, 4),
        "iptm": round(iptm, 4),
        "ptm": round(ptm, 4),
        "pep_mean_plddt": round(pep_plddt, 2) if pep_plddt is not None else None,
        "all_model_iptm": all_iptm,
        "best_model": top_pdb.name,
        "ensemble_count": len(pdbs),
        "ensemble_ca_rmsd_to_top1_median_A": round(float(np.median(spreads)), 2) if spreads else None,
        **rec_metrics,
    }
    return pep_atoms, meta


def parse_protenix_top_pose(
    ptx_dir: Path,
    ref_tlr4_ca: np.ndarray,
    ref_md2_ca: np.ndarray,
    pep_len: int,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    conf_jsons = sorted(ptx_dir.rglob("*summary_confidence*.json"))
    if not conf_jsons:
        conf_jsons = sorted(ptx_dir.rglob("*confidence*.json"))
    assert conf_jsons, f"No Protenix confidence JSONs in {ptx_dir}"

    models = []
    for cj in conf_jsons:
        d = json.loads(cj.read_text())
        if "ranking_score" not in d:
            continue
        # Find sibling structure file
        stem = cj.name.replace("summary_confidence_", "").replace("confidence_", "").replace(".json", "")
        cand = list(cj.parent.glob(f"*{stem}*.cif")) + list(cj.parent.glob(f"*{stem}*.pdb"))
        if not cand:
            # Match by sample index in filename
            m = re.search(r"(sample_\d+)", cj.name)
            if m:
                cand = [f for f in cj.parent.glob("*.cif") if m.group(1) in f.name]
        if not cand:
            continue
        models.append((float(d["ranking_score"]), cand[0], d))

    assert models, f"Could not pair Protenix confidence JSONs with CIFs in {ptx_dir}"
    models.sort(key=lambda x: x[0], reverse=True)
    top_sc, top_cif, top_d = models[0]
    pep_atoms, rec_metrics = align_complex_to_3fxi(load_structure(top_cif), ref_tlr4_ca, ref_md2_ca, pep_len)
    top_ca = extract_ca_array(pep_atoms)

    # Pairwise peptide RMSD across all 25 models to top-1
    spreads = []
    for _, cif, _ in models[1:]:
        pa, _ = align_complex_to_3fxi(load_structure(cif), ref_tlr4_ca, ref_md2_ca, pep_len)
        ca = extract_ca_array(pa)
        if top_ca is not None and ca is not None and len(ca) == len(top_ca):
            spreads.append(rmsd(ca, top_ca))

    # Extract chain-pair ipTM if present (chain 2 = peptide with chain 0 TLR4 and chain 1 MD-2)
    cp_iptm = top_d.get("chain_pair_iptm")
    pep_iptm_tlr4 = round(float(cp_iptm[0][2]), 4) if isinstance(cp_iptm, list) and len(cp_iptm) >= 3 else None
    pep_iptm_md2 = round(float(cp_iptm[1][2]), 4) if isinstance(cp_iptm, list) and len(cp_iptm) >= 3 else None

    meta = {
        "native_score_name": "Protenix ranking_score",
        "native_score": round(top_sc, 4),
        "iptm": round(float(top_d.get("iptm", 0.0)), 4),
        "ptm": round(float(top_d.get("ptm", 0.0)), 4),
        "pep_tlr4_iptm": pep_iptm_tlr4,
        "pep_md2_iptm": pep_iptm_md2,
        "pep_mean_plddt": round(float(np.mean([a["bfac"] for a in pep_atoms])), 2),
        "best_model": f"{top_cif.parent.parent.name}/{top_cif.name}",
        "ensemble_count": len(models),
        "score_range": [round(models[-1][0], 4), round(models[0][0], 4)],
        "ensemble_ca_rmsd_to_top1_median_A": round(float(np.median(spreads)), 2) if spreads else None,
        **rec_metrics,
    }
    return pep_atoms, meta


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs-dir", required=True, type=Path)
    ap.add_argument("--receptor-dir", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--pep-id", default="LF10")
    ap.add_argument("--pep-len", type=int, default=10)
    args = ap.parse_args()

    ref_rec_atoms = parse_pdb_atoms((args.receptor_dir / "tlr4_md2_3fxi.pdb").read_text())
    ref_ca = split_chains_ca(ref_rec_atoms)
    ref_tlr4_ca = np.array([a["xyz"] for a in ref_ca["A"]])
    ref_md2_ca = np.array([a["xyz"] for a in ref_ca["C"]])
    lps_atoms = parse_pdb_atoms((args.receptor_dir / "lps_3fxi_ref.pdb").read_text())
    lps_xyz = np.array([a["xyz"] for a in lps_atoms])

    args.out_dir.mkdir(parents=True, exist_ok=True)
    pid = args.pep_id
    pep_len = args.pep_len
    print(f"\n================ Evaluating {pid} ({pep_len} aa) ================")
    methods_out: dict[str, Any] = {}
    aligned_poses: dict[str, list[dict[str, Any]]] = {}

    runners = [
        ("af2",      lambda: parse_af2_top_pose(args.runs_dir / "af2" / pid, ref_tlr4_ca, ref_md2_ca, pep_len)),
        ("protenix", lambda: parse_protenix_top_pose(args.runs_dir / "protenix" / pid, ref_tlr4_ca, ref_md2_ca, pep_len)),
        ("haddock",  lambda: parse_haddock_top_pose(args.runs_dir / "haddock" / pid, ref_tlr4_ca, ref_md2_ca, pep_len)),
        ("vina",     lambda: parse_vina_top_pose(args.runs_dir / "vina" / pid)),
    ]

    for mkey, fn in runners:
        try:
            pep_atoms, meta = fn()
            geom = analyze_pose_geometry(pep_atoms, ref_rec_atoms, lps_xyz)
            out_pdb = args.out_dir / f"pep_{pid.lower()}_{mkey}.pdb"
            write_pdb(pep_atoms, out_pdb, chain_override="P", header=f"{pid} top-1 pose from {mkey} aligned to 3FXI")
            aligned_poses[mkey] = pep_atoms
            methods_out[mkey] = {**meta, **geom, "pdb_file": out_pdb.name}
            print(
                f"  {mkey:9s} | score={meta['native_score']} | site={geom['site_class']:20s} "
                f"| LPS_d={geom['lps_centroid_dist_A']:5.2f}A | LPS_ov={geom['lps_overlap_frac']:.2f} "
                f"| MD2_poc_res={geom['n_md2_pocket_res_contacts']:2d} | TLR4_res={geom['n_tlr4_res_contacts']:2d}"
            )
        except Exception as exc:
            print(f"  {mkey:9s} | SKIPPED/ERROR: {exc}")
            methods_out[mkey] = {"error": str(exc)}

    keys = [k for k in ("af2", "protenix", "haddock", "vina") if k in aligned_poses]
    centroid_mat: dict[str, dict[str, float]] = {k: {} for k in keys}
    ca_rmsd_mat: dict[str, dict[str, float | None]] = {k: {} for k in keys}
    for k1 in keys:
        c1 = np.mean([a["xyz"] for a in aligned_poses[k1]], axis=0)
        ca1 = extract_ca_array(aligned_poses[k1])
        for k2 in keys:
            c2 = np.mean([a["xyz"] for a in aligned_poses[k2]], axis=0)
            ca2 = extract_ca_array(aligned_poses[k2])
            centroid_mat[k1][k2] = round(float(np.linalg.norm(c1 - c2)), 2)
            if ca1 is not None and ca2 is not None and len(ca1) == len(ca2):
                ca_rmsd_mat[k1][k2] = round(rmsd(ca1, ca2), 2)
            else:
                ca_rmsd_mat[k1][k2] = None

    summary: dict[str, Any] = {
        "receptor": "3FXI (Human TLR4 chain A 27-627 + MD-2 chain C 19-158)",
        "peptide": {
            "id": pid,
            "name": pid,
            "length": pep_len,
            "md_avg_rmsd_nm": 1.467,
            "md_hbonds": 8.667,
            "md_rank": 1,
            "methods": methods_out,
            "pairwise_centroid_dist_A": centroid_mat,
            "pairwise_ca_rmsd_A": ca_rmsd_mat,
        },
    }

    out_json = args.out_dir / "benchmark_metrics.json"
    out_json.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"\nSaved full metrics to {out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
