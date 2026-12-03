# Pre-Registered Benchmark Plan — LF10 vs. Human TLR4–MD-2 (`3FXI`)

## 1. Objective
Compare four distinct structural prediction and molecular docking paradigms on human **TLR4–MD-2** (`PDB 3FXI`, Chain A = TLR4 ectodomain residues 27–627, 601 aa; Chain C = MD-2 residues 19–158, 140 aa; zero chain breaks) using **LF10**, a 10-residue candidate peptide that produced the lowest average binding RMSD (`1.467 nm`, v2 run) in a 100 ns all-atom MD screen against `3FXI`.

## 2. Structural & Training-Set Disclosures (Pre-Registered)
1. **No experimental TLR4–MD-2–peptide crystal or cryo-EM structure exists in the PDB** (0 of 28 human/mouse TLR4 and MD-2 entries contain a linear peptide or endogenous protein DAMP; see [`DESIGN_NOTES.md`](DESIGN_NOTES.md)). Therefore, unlike the MOR pilot (`8F7Q`), there is **no experimental ground-truth peptide pose** to score RMSD against.
2. **Receptor training overlap:** `PDB 3FXI` was released `2009-03-03` (before the training cutoffs of AlphaFold2-Multimer v3 and Protenix `base_default_v1.0.0`), so the human TLR4–MD-2 heterodimer fold is in every co-folding model's training set. However, **LF10 has never been crystallized with TLR4–MD-2**, so peptide placement and interface contacts are genuinely blind across all four engines.
3. **MD stability ≠ experimental affinity:** 100 ns MD binding RMSD and H-bond counts measure pose stability, not thermodynamic binding free energy (MM-PBSA/ABFE) or wet-lab K_D/IC_50. Furthermore, LF10 exhibited a run-to-run discrepancy between original (`2.941 nm`) and v2 (`1.467 nm`) MD runs. All results are interpreted strictly as **cross-method structural agreement**, not proof of physiological binding.

## 3. Four Methods Compared

| Method | Paradigm | Protocol | Blind Top-1 Criterion |
|---|---|---|---|
| **AlphaFold2-Multimer v3** (ColabFold 1.6.3) | MSA + Evoformer + template co-folding | 3 chains (TLR4 + MD-2 + LF10), precomputed MSAs, custom `3fxi.cif` template, 5 models, 6 recycles (`recycle-early-stop-tolerance 0.0`), no Amber relax | `rank_001` (`0.8 * ipTM + 0.2 * pTM`) |
| **Protenix 2.0.0** | AF3-class all-atom diffusion co-folding | 3 chains, precomputed MSAs, 5 seeds × 5 samples = 25 models, 3 recycles, 200 diffusion steps | Highest `ranking_score` across 25 models |
| **HADDOCK3 (2025.11.0)** | Blind physics-based flexible docking | `ranair = true` (zero site bias), 3-conformer de novo peptide ensemble (extended / PPII / α-helix), `sampling=1000 → seletop=150 → flexref → emref`, pH 7.4 charged termini | Lowest `emref` HADDOCK score |
| **AutoDock Vina (1.2.5)** | Rigid-receptor force-field docking | LPS-centered MD-2/TLR4 pocket box (`27.16 × 33.23 × 38.00 Å`), Meeko pH 7.4 zwitterion, `exhaustiveness=32`, 3 seeds × 20 modes (`energy_range=10`) + `--randomize_only` control | Lowest binding energy (kcal/mol) across seeds 1–3 |

## 4. Pre-Registered Evaluation Metrics
Every predicted pose is chosen **blindly by its own method's native top-1 rank** before any cross-method comparison:
1. **Receptor frame fidelity:** TLR4 (601 Cα) and MD-2 (140 Cα) RMSD to `3FXI` after Kabsch superposition.
2. **Site localization:** heavy-atom contacts (< 4.5 Å) to MD-2 LPS cavity vs. TLR4 ectodomain, centroid distance to crystallographic LPS Ra (`3FXI`), and minimum heavy-atom distances to MD-2 **Phe126** (agonist switch), **Cys133** (deep hydrophobic pocket), **Arg90/Lys122** (phosphate rim), and **TLR4 Arg264/Lys388**.
3. **Cross-method convergence:** pairwise 4×4 peptide centroid distance matrix in the shared `3FXI` coordinate frame, plus within-method ensemble spread.
