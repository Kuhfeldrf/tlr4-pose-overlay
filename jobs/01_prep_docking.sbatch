#!/bin/bash
#SBATCH --job-name=tlr4_prep
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/kuhfeldr-TLR4_pose/logs/01_prep_docking_%j.log
set -euo pipefail

WS=/scratch/kuhfeldr-TLR4_pose
cd "$WS"
echo "[$(date -Is)] host=$(hostname) preparing HADDOCK3 and AutoDock Vina inputs"

/home/kuhfeldr/haddock3-env/bin/python scripts/01_build_docking_inputs.py \
  --mode haddock \
  --manifest inputs/peptides.tsv \
  --receptor-pdb inputs/receptor/tlr4_md2_3fxi.pdb \
  --out-dir inputs

/scratch/kuhfeldr-Kuhfeld_temp/AutoDock/opt/env-autodock/bin/python scripts/01_build_docking_inputs.py \
  --mode vina \
  --manifest inputs/peptides.tsv \
  --receptor-pdb inputs/receptor/tlr4_md2_3fxi.pdb \
  --out-dir inputs

# Independent assertions
for p in LF10; do
  [ -s "inputs/conformers/ensemble/${p}.pdb" ] || { echo "FAIL missing ensemble $p" >&2; exit 1; }
  [ -s "inputs/ligand_pdbqt/${p}.pdbqt" ]      || { echo "FAIL missing pdbqt $p" >&2; exit 1; }
  grep -q '^ROOT' "inputs/ligand_pdbqt/${p}.pdbqt" || { echo "FAIL bad pdbqt $p" >&2; exit 1; }
done
[ -s "inputs/receptor/tlr4_md2_haddock.pdb" ] || { echo "FAIL missing haddock receptor" >&2; exit 1; }
[ -s "inputs/receptor/tlr4_md2_3fxi.pdbqt" ]  || { echo "FAIL missing vina receptor" >&2; exit 1; }
echo "DOCKING_PREP_OK"
