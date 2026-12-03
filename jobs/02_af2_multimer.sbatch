#!/bin/bash
#SBATCH --job-name=tlr4_af2
#SBATCH --partition=short
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/kuhfeldr-TLR4_pose/logs/02_af2_multimer_%j.log
set -euo pipefail

WS=/scratch/kuhfeldr-TLR4_pose
CF=/scratch/kuhfeldr-Kuhfeld_temp/localcolabfold
export LD_LIBRARY_PATH="$CF/colabfold-conda/lib:${LD_LIBRARY_PATH:-}"
export PYTHONUNBUFFERED=1

WORK="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/tlr4_af2_${SLURM_JOB_ID}"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$WORK/a3m" "$WORK/tpl"

echo "[$(date -Is)] host=$(hostname)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

( cd "$WS/inputs/a3m" && sha256sum -c SHA256SUMS )
cp "$WS/inputs/receptor/3fxi.cif" "$WORK/tpl/3fxi.cif"

python3 "$WS/scripts/make_tlr4_cofold_inputs.py" \
  --manifest "$WS/inputs/peptides.tsv" \
  --tlr4-fasta "$WS/inputs/receptor/tlr4_chainA.fasta" \
  --md2-fasta "$WS/inputs/receptor/md2_chainC.fasta" \
  --tlr4-a3m "$WS/inputs/a3m/tlr4_chainA.a3m" \
  --md2-a3m "$WS/inputs/a3m/md2_chainC.a3m" \
  --af2-out "$WORK/a3m"

for PEP in LF10; do
  echo "================ AF2-Multimer: $PEP ================"
  OUT_LOC="$WORK/out_$PEP"
  mkdir -p "$OUT_LOC"
  T0=$(date +%s)
  "$CF/colabfold-conda/bin/colabfold_batch" \
    --model-type alphafold2_multimer_v3 \
    --num-models 5 \
    --num-recycle 6 \
    --recycle-early-stop-tolerance 0.0 \
    --rank multimer \
    --num-relax 0 \
    --templates --custom-template-path "$WORK/tpl" \
    "$WORK/a3m/${PEP}.a3m" "$OUT_LOC" 2>&1 | tail -40
  ELAPSED=$(( $(date +%s) - T0 ))
  echo "[$(date -Is)] $PEP done in ${ELAPSED}s"

  NPDB=$(find "$OUT_LOC" -maxdepth 1 -name '*_unrelaxed_rank_*.pdb' | wc -l)
  NJS=$(find "$OUT_LOC" -maxdepth 1 -name '*_scores_rank_*.json' | wc -l)
  echo "  $PEP: ranked PDBs=$NPDB score JSONs=$NJS"
  [ "$NPDB" -eq 5 ] || { echo "FAIL $PEP: expected 5 PDBs, got $NPDB" >&2; exit 1; }
  [ "$NJS" -eq 5 ]  || { echo "FAIL $PEP: expected 5 JSONs, got $NJS" >&2; exit 1; }

  DEST="$WS/runs/af2/$PEP"
  mkdir -p "$DEST"
  cp -r "$OUT_LOC"/. "$DEST"/
  echo "elapsed_seconds=$ELAPSED" > "$DEST/timing.txt"
done

echo "AF2_MULTIMER_ALL_OK"
