# TLR4–MD-2 Pose Benchmark & Overlay — Design Notes

*Saved: 2026-12-03 | Status: Pending colleague check for experimental TLR4 peptide data*

## 1. Goal & Context
Replicate the blind structure-prediction benchmark and interactive 3Dmol.js pose overlay built for the μ-opioid receptor ([`met-enkephalin-pose-overlay`](https://kuhfeldrf.github.io/met-enkephalin-pose-overlay/)) for the **TLR4–MD-2** complex—the primary initial receptor target in the NIH R50 proposal (`../r50_ref/Combined Abstract Strategy References V2 (3).docx`, supporting `R01HD109193`, `R01HD097367`, and `R01HD106140`).

### Signature Benchmark Standards (from `Kuhfeldrf` MOR pilot repos)
Match the rigor established across `met-enkephalin-pose-overlay`, `MOR_peptide_binding`, `MOR_pharmacophore`, and `oprm1-opes-activation`:
- **Pre-registered acceptance criteria** (R50 Testing Plan: `≤ 3 Å` backbone/ligand RMSD for blind pose recovery; AUROC enrichment of known binders over length-matched decoys).
- **Blind top-1 selection:** each method picks its own top-ranked pose *before* any comparison to experimental coordinates.
- **Explicit training-cutoff audit:** check release dates against model training cutoffs (e.g., Protenix `base_default_v1.0.0` cutoff `2021-09-30`) and disclose homologous structures that were in training.
- **Candid limitations section:** explicitly state *"What this figure does not show"* (e.g., pose recovery ≠ screening discrimination; static co-folding ≠ physiological affinity).
- **Static GitHub Pages artifact:** 3Dmol.js interactive overlay (`docs/index.html`) + aligned PDBs, dark/light theme, measurement table, and provenance cards.

---

## 2. Core Finding: RCSB PDB Audit of TLR4 & MD-2 (All 28 Entries)

Querying RCSB PDB across UniProt accessions `O00206` (human TLR4), `Q9QUK6` (mouse TLR4), `Q9Y6Y9` (human MD-2 / LY96), and `Q9JHF9` (mouse MD-2), plus full-text searches for `"TLR4"`, `"Toll-like receptor 4"`, and `"MD-2"`, returns **28 unique experimental structures**:

**Key gap:** **0 of 28** experimental TLR4/MD-2 structures in the PDB contain a bound linear peptide or endogenous protein DAMP (no HMGB1, S100A8/A9, β-defensin, HSP60/70, or milk peptide complex).

### Relevant Experimental Structures for Benchmarking

| PDB ID | Release Date | Res. | Species | Complex / Ligand | Post-`2021-09-30`? | Notes |
|---|---|---|---|---|---|---|
| `8WO1` | `2024-10-09` | 2.24 Å | **Human** | TLR4 / MD-2 / **DLAM5** (cryo-EM) | **Yes** | Best blind human pocket recovery target (analog of `8F7Q`) |
| `8WTA` | `2024-10-23` | 2.90 Å | **Human** | TLR4 / MD-2 / **DLAM3** (cryo-EM) | **Yes** | Post-cutoff human cryo-EM |
| `9J03` | `2025-05-14` | 2.70 Å | **Human** | TLR4 / MD-2 / **DLAM1** (cryo-EM) | **Yes** | Post-cutoff human cryo-EM |
| `7MLM` | `2021-07-28` | 2.10 Å | Mouse | TLR4 / MD-2 / **C16-sulfatide** (X-ray) | No | **Only endogenous ligand** with a solved TLR4–MD-2 structure (glycolipid, not peptide) |
| `5IJC` | `2016-04-27` | 2.57 Å | Mouse | TLR4 / MD-2 / **Neoseptin-3** (X-ray) | No | Closest to a peptide (synthetic peptidomimetic asymmetric dimer) |
| `3FXI` | `2009-03-03` | 3.10 Å | **Human** | TLR4 / MD-2 / ***E. coli* LPS Ra** (X-ray) | No | Canonical active 2:2:2 reference (already in `peptide-md-docking`) |
| `4G8A` | `2012-10-17` | 2.40 Å | **Human** | TLR4 (D299G/T399I) / MD-2 / **LPS** | No | Higher-res human LPS complex |
| `2Z65` | `2007-09-18` | 2.70 Å | **Human** | TLR4 TV3 hybrid / MD-2 / **Eritoran** | No | Canonical antagonist-bound MD-2 conformation |
| `9XCN` | `2026-10-28` | 2.72 Å | **Human** | **TLR4–TIRAP–MyD88** TIR domain (cryo-EM) | **Yes** | Purely endogenous human protein–protein complex, but intracellular TIR domain (not extracellular MD-2 pocket) |

*(Other 19 entries: `2E56`, `2E59`, `2Z62`, `2Z63`, `2Z64`, `2Z66`, `3UL7`, `3UL8`, `3UL9`, `3ULA`, `3VQ1`, `3VQ2`, `5IJB`, `5IJD`, `5NAM`, `5NAO`, `8WQT`, `8WRY`, `8WSA` — apo, VLRB hybrids, TM-domain NMR, mouse LPS/lipid IVa/DLAM complexes.)*

---

## 3. Recommended Path Forward: Two-Track Benchmark (Option C)

### Track 1 — Blind Experimental Pocket Pose Recovery (`8WO1`, optional `7MLM` / `5IJC`)
* **Target:** `PDB 8WO1` (human TLR4–MD-2–DLAM5, 2.24 Å cryo-EM, released `2024-10-09`), optionally paired with `7MLM` (endogenous C16-sulfatide) and/or `5IJC` (Neoseptin-3 peptidomimetic).
* **Methods (all-atom ligand + receptor):** Protenix + MSA, Chai-1, Boltz-1/2 (optional), HADDOCK3 / AutoDock Vina or GNINA.
* **Metrics:**
  - Ligand heavy-atom RMSD after sequence-aligned TLR4/MD-2 superposition.
  - Receptor / MD-2 Cα RMSD.
  - Key anchor distances (analogous to `Tyr1–Asp149` in MOR): phosphate contacts to **MD-2 Arg90 / Lys122** and **TLR4\* Lys388 / Arg264**, plus the **MD-2 Phe126 switch loop** conformation.
* **Explicit disclosure:** `3FXI` (LPS) and `2Z65` (Eritoran) were in training, so the MD-2 hydrophobic pocket itself was learnable; and because 0 of 28 PDB entries contain a linear peptide, Track 1 validates *pocket geometry and all-atom ligand placement*, not peptide scoring.

### Track 2 — Peptide Discrimination & Cross-Method Consensus (All 4 Peptide Engines)
* **Why needed:** Track 1 cannot benchmark **AlphaFold-Multimer** (named in the R50 as the primary peptide co-folder) or linear peptide sequences.
* **Methods:** AlphaFold-Multimer (ColabFold), Protenix + MSA, Chai-1, and HADDOCK3 blind (`ranair`).
* **Literature baseline peptide set (endogenous HMGB1-derived):**
  - **Active binder:** `P5779` (**`FSSE`**) — HMGB1-derived tetrapeptide shown by SPR to bind human MD-2 directly (low-nM IC₅₀) and inhibit HMGB1–TLR4 signaling without blocking LPS (Yang et al., *J. Exp. Med.* 2015).
  - **Length-matched non-binding controls (same assay):** **`SFSE`**, **`FEED`**, **`FEEE`**, **`SSE`**.
* **Colleague / Lab Experimental Peptide Slot (TO BE FILLED AFTER CHECKING WITH COLLEAGUE):**
  - Replace or augment `FSSE` with experimentally validated TLR4-active peptides + matched inactive peptides from internal/collaborator experiments!
* **Metrics:**
  1. **Cross-method pose convergence:** pairwise peptide backbone/heavy-atom RMSD and MD-2/TLR4 contact-site agreement across AF-Multimer, Protenix, Chai-1, and HADDOCK3.
  2. **Binder vs. non-binder separation:** ipTM / ranking score / interface PAE / HADDOCK score separation of active peptides vs. length-matched inactive controls (if static co-folders fail to separate them, this empirically motivates the R50's MD + MM/PBSA tier).

---

## 4. Checklist for Colleague Discussion (What Makes Experimental Peptide Data Ideal for Track 2)

When checking whether experimental peptide data exists, these details will make the benchmark strongest:
1. **Exact peptide sequences** (including any N-/C-terminal modifications, disulfide bonds, or phosphorylation states).
2. **Active vs. inactive controls:** ideally length-matched or sequence-similar peptides tested in the *same* assay that showed **no activity** (critical to avoid length-confounding, as seen in the MOR pilot).
3. **Target specificity evidence:** was TLR4–MD-2 engagement confirmed directly (e.g., SPR/BLI against MD-2 or TLR4, HEK-Blue hTLR4 reporter, TLR4-KO/TAK-242 blocking, or LPS-free endotoxin testing), vs. general THP-1/macrophage cytokine modulation (where a peptide could act via LPS sequestration or another PRR)?
4. **Mode of action & potency:** agonist vs. antagonist (vs. LPS co-treatment inhibitor), and quantitative EC₅₀ / IC₅₀ / K_D if available.
5. **Any structural or mutagenesis clues:** known binding partner (MD-2 pocket vs. TLR4 ectodomain vs. TLR4–MD-2 dimerization interface), competing ligand (LPS vs. HMGB1), or point-mutant data.

---

## 5. Planned Repository Structure (When Ready to Build)

```text
TLR4_pose/
├── PLAN.md                     # Pre-registered acceptance criteria & PDB cutoff audit
├── DESIGN_NOTES.md             # This file
├── scripts/
│   ├── 00_prepare_receptors.py # Fetch & clean 8WO1 (+ optional 7MLM / 5IJC / 3FXI)
│   ├── 01_build_inputs.py      # Generate matched inputs for AF-Multimer, Protenix, Chai-1, HADDOCK3
│   └── 02_evaluate_poses.py    # Blind top-1 selection, aligned RMSD, anchor geometry, control AUROC
├── jobs/                       # ORCA HPC SLURM scripts (aligned with MOR_peptide_binding / hpc.cqls)
└── docs/                       # GitHub Pages 3Dmol.js pose overlay (Track 1 + Track 2 views)
    └── index.html
```

---

## 6. Key References
- **Fu Y, Kim H, Lee DS, Han AR, Heine H, Zamyatina A, Kim HM.** *Structural insight into TLR4/MD-2 activation by synthetic LPS mimetics with distinct binding modes.* Nat Commun. 2025. DOI: `10.1038/s41467-025-59550-3` (`PDB 8WO1`, `8WTA`, `9J03`).
- **Su L, Athamna M, Wang Y, et al. (Beutler B).** *Sulfatides are endogenous ligands for the TLR4–MD-2 complex.* PNAS. 2021. DOI: `10.1073/pnas.2105316118` (`PDB 7MLM`).
- **Wang Y, Su L, Morin MD, et al. (Boger DL, Beutler B).** *TLR4/MD-2 activation by a synthetic agonist with no similarity to LPS.* PNAS. 2016. DOI: `10.1073/pnas.1525639113` (`PDB 5IJC`).
- **Yang H, Wang H, Ju Z, et al. (Tracey KJ).** *MD-2 is required for disulfide HMGB1-dependent TLR4 signaling.* J Exp Med. 2015;212(1):5–14. DOI: `10.1084/jem.20141318` (HMGB1–MD-2 binding; `P5779` `FSSE` peptide antagonist & `SFSE`/`FEED`/`FEEE`/`SSE` negative controls).
- **Park BS, Song DH, Kim HM, Choi BS, Lee H, Lee JO.** *The structural basis of lipopolysaccharide recognition by the TLR4–MD-2 complex.* Nature. 2009;458:1191–1195. DOI: `10.1038/nature07830` (`PDB 3FXI`).
- **Liang N, Beverly RL, Scottoline BP, Dallas DC.** *Peptides Derived from In Vitro and In Vivo Digestion of Human Milk Are Immunomodulatory in THP-1 Human Macrophages.* J Nutr. 2022;152(1):331–342. DOI: `10.1093/jn/nxab350`.
