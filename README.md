# TLR4–MD-2 Pose Overlay & Four-Method Benchmark (`LF10`)

Cross-method structural benchmark comparing four co-folding and physics-based molecular docking engines on the human **TLR4–MD-2** innate immune receptor complex (`PDB 3FXI`, Chain A TLR4 27–627 + Chain C MD-2 19–158) using **LF10**, a milk-derived peptide with experimentally determined micromolar binding affinity to the TLR4–MD-2 complex (and ranked first in pose stability, `1.467 nm` avg binding RMSD, across a 100 ns all-atom MD screen against `3FXI`).

**[kuhfeldrf.github.io/tlr4-pose-overlay](https://kuhfeldrf.github.io/tlr4-pose-overlay/)** — interactive **3Dmol.js pose overlay** deployed from [`docs/index.html`](docs/index.html) via GitHub Pages.

**Each predicted pose is the model its own engine ranked first, chosen blindly before any cross-method structural comparison.**

---

## Key Result — LF10

| Method | Predicted Site | Native Score | Pep pLDDT | LPS Centroid Dist (Å) | LPS Overlap | MD-2 Pocket / TLR4 Res | Ensemble Spread (Å) | Rec Cα RMSD (Å) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **AF2-Multimer v3** (ColabFold) | **MD-2 LPS pocket** | 0.9220 | 33.5 | **2.12** | **100%** | 10 / 1 | **4.83** (5 models) | 0.41 |
| **Protenix 2.0.0** (AF3-class) | **MD-2 LPS pocket** | 0.9307 | 48.2 | 6.55 | 70% | 7 / 10 | 8.03 (25 models) | 3.10 |
| **HADDOCK3 blind** (`ranair`) | TLR4–MD-2 interface | −93.07 | — | 17.35 | 19% | 1 / 15 | 22.10 (top 10) | 0.83 |
| **AutoDock Vina 1.2.5** (box) | **MD-2 LPS pocket** | −8.245 | — | 6.86 | **100%** | 20 / 0 | 1.37 (3 seeds) | 0.00 |

**Cross-method convergence:** With zero pocket restraints, both independent deep-learning co-folding engines (**AlphaFold2-Multimer v3** and **Protenix 2.0.0**) place LF10 inside the **MD-2 hydrophobic LPS cavity** within **5.49 Å** centroid distance of each other (70–100% spatial overlap with crystallographic LPS Ra, contacting MD-2 `Phe126`, `Lys122`, `Arg90`, and TLR4 `Arg264`). Pocket-boxed AutoDock Vina likewise packs LF10 inside MD-2 (−8.245 kcal/mol), whereas blind rigid-receptor HADDOCK3 parks LF10 on the outer TLR4–MD-2 rim (`TLR4 Arg264`, 2.49 Å).

---

## Three Things This Benchmark Does Not Show

1. **No experimental TLR4–MD-2–peptide crystal exists.** While LF10 has experimentally measured micromolar binding affinity to TLR4–MD-2, zero of the 28 human and mouse TLR4/MD-2 entries in the RCSB PDB ([`DESIGN_NOTES.md`](DESIGN_NOTES.md)) contain a bound linear peptide. Agreement between AlphaFold2-Multimer and Protenix is **cross-algorithm structural consensus**, not crystallographic RMSD accuracy.
2. **Global complex ipTM is saturated by TLR4–MD-2.** Because the 741-aa TLR4–MD-2 heterodimer (`PDB 3FXI`, 2009) is in every co-folder's training set, global `ipTM` remains ≥ 0.92 even while peptide-level pLDDT is modest (`33.5` in AF2-Multimer, `48.2` in Protenix). Global ipTM should not be cited as peptide binding confidence.
3. **Opposite docking biases.** AutoDock Vina is constrained to the LPS pocket box (and samples 78 rotatable branches on a rigid receptor), whereas blind rigid-receptor HADDOCK3 cannot open the narrow MD-2 entrance enough for a 10-mer peptide during `rigidbody` and instead docks LF10 along the outer TLR4–MD-2 rim.

---

## Repository Layout

```text
TLR4_pose/
├── PLAN.md                          # Pre-registered benchmark protocol & disclosures
├── DESIGN_NOTES.md                  # Full 28-entry RCSB PDB audit for TLR4 & MD-2
├── inputs/
│   └── receptor/                    # Canonical 3FXI chains A+C, LPS ref, pocket_box.json, SHA256SUMS
├── scripts/
│   ├── 00_prepare_receptor.py       # Parse official 3FXI.cif, assert sentinels & zero gaps
│   ├── 01_build_docking_inputs.py   # 3-conformer PeptideBuilder ensembles + pH 7.4 Meeko PDBQTs
│   ├── make_tlr4_cofold_inputs.py   # Assemble 3-chain A3M (AF2) and JSON (Protenix)
│   └── 02_evaluate_and_align.py     # Blind top-1 selection, Kabsch alignment, contact & matrix scoring
├── jobs/                            # ORCA HPC SLURM scripts (00_receptor_msa .. 06_vina)
├── results/                         # Aligned top-1 PDBs + benchmark_metrics.json
└── docs/                            # GitHub Pages 3Dmol.js interactive pose overlay
    ├── index.html
    ├── benchmark_metrics.json
    ├── receptor_3fxi_tlr4_md2.pdb
    ├── lps_3fxi_ref.pdb
    └── pep_lf10_{af2,protenix,haddock,vina}.pdb
```

## Reproducing on ORCA HPC

Provide your peptide manifest at `inputs/peptides.tsv` (tab-delimited `pep_id`, `sequence`), then:

```bash
# 1. Prepare canonical 3FXI receptor assets (TLR4 chain A + MD-2 chain C)
curl -sL https://files.rcsb.org/download/3FXI.cif -o 3FXI.cif
python3 scripts/00_prepare_receptor.py --cif 3FXI.cif --out-dir inputs/receptor

# 2. Stage to ORCA scratch and submit the SLURM DAG
ws_allocate TLR4_pose 30
J_MSA=$(sbatch --parsable jobs/00_receptor_msa.sbatch)
J_PREP=$(sbatch --parsable jobs/01_prep_docking.sbatch)
sbatch --dependency=afterok:$J_MSA  jobs/02_af2_multimer.sbatch
sbatch --dependency=afterok:$J_MSA  jobs/03_protenix.sbatch
sbatch --dependency=afterok:$J_PREP --export=ALL,PEP=LF10 jobs/05_haddock3_blind.sbatch
sbatch --dependency=afterok:$J_PREP jobs/06_vina.sbatch

# 3. Align, score, and export poses
python3 scripts/02_evaluate_and_align.py \
  --runs-dir runs --receptor-dir inputs/receptor --out-dir results
```

## References

- Park BS, Song DH, Kim HM, Choi BS, Lee H, Lee JO. *The structural basis of lipopolysaccharide recognition by the TLR4–MD-2 complex.* Nature. 2009;458:1191–1195. DOI: `10.1038/nature07830` (`PDB 3FXI`).
- Evans R, O'Neill M, Pritzel A, et al. *Protein complex prediction with AlphaFold-Multimer.* bioRxiv. 2021. DOI: `10.1101/2021.10.04.463034`.
- Hoegen Dijkhof LR, Rönkkö TKE, von Vegesack HC, Lenzing J, Hauser AS. *Deep learning in GPCR drug discovery: benchmarking the path to accurate peptide binding.* Brief Bioinform. 2025;26(2):bbaf186. DOI: `10.1093/bib/bbaf186`.
- Fu Y, Kim H, Lee DS, et al. *Structural insight into TLR4/MD-2 activation by synthetic LPS mimetics with distinct binding modes.* Nat Commun. 2025. DOI: `10.1038/s41467-025-59550-3` (`PDB 8WO1`).
- Su L, Athamna M, Wang Y, et al. *Sulfatides are endogenous ligands for the TLR4–MD-2 complex.* PNAS. 2021. DOI: `10.1073/pnas.2105316118` (`PDB 7MLM`).
- Yang H, Wang H, Ju Z, et al. *MD-2 is required for disulfide HMGB1-dependent TLR4 signaling.* J Exp Med. 2015;212(1):5–14. DOI: `10.1084/jem.20141318`.
- Liang N, Beverly RL, Scottoline BP, Dallas DC. *Peptides Derived from In Vitro and In Vivo Digestion of Human Milk Are Immunomodulatory in THP-1 Human Macrophages.* J Nutr. 2022;152(1):331–342. DOI: `10.1093/jn/nxab350`.
