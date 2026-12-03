#!/bin/bash
#SBATCH --job-name=tlr4_ptx
#SBATCH --partition=short
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=02:30:00
#SBATCH --output=/scratch/kuhfeldr-TLR4_pose/logs/03_protenix_%j.log
set -euo pipefail

WS=/scratch/kuhfeldr-TLR4_pose
PXENV=/scratch/kuhfeldr-Kuhfeld_temp/miniforge3/envs/mor-protenix
export PROTENIX_ROOT_DIR=/scratch/kuhfeldr-Kuhfeld_temp/MOR_demo_analysis/.cache/protenix
export CUDA_HOME="$PXENV"
export PYTHONUNBUFFERED=1
# Tripwire: Protenix must use precomputed MSAs and never poll external server
export MMSEQS_SERVICE_HOST_URL="http://127.0.0.1:9/api/msa"

WORK="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/tlr4_ptx_${SLURM_JOB_ID}"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$WORK/in" "$WORK/out"

echo "[$(date -Is)] host=$(hostname)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

( cd "$WS/inputs/a3m" && sha256sum -c SHA256SUMS )

python3 "$WS/scripts/make_tlr4_cofold_inputs.py" \
  --manifest "$WS/inputs/peptides.tsv" \
  --tlr4-fasta "$WS/inputs/receptor/tlr4_chainA.fasta" \
  --md2-fasta "$WS/inputs/receptor/md2_chainC.fasta" \
  --tlr4-a3m "$WS/inputs/a3m/tlr4_chainA.a3m" \
  --md2-a3m "$WS/inputs/a3m/md2_chainC.a3m" \
  --protenix-out "$WORK/in"

for PEP in LF10; do
  echo "================ Protenix 2.0.0: $PEP ================"
  "$PXENV/bin/python" - "$WORK/in/${PEP}.json" <<'PY'
import json, sys
from runner.msa_search import need_msa_search
for task in json.load(open(sys.argv[1])):
    need = need_msa_search(task)
    print(f"need_msa_search({task['name']}) = {need}")
    if need:
        sys.exit("FAIL: Protenix would contact external MSA server")
PY

  OUT_LOC="$WORK/out/$PEP"
  mkdir -p "$OUT_LOC"
  T0=$(date +%s)
  "$PXENV/bin/protenix" pred \
    -i "$WORK/in/${PEP}.json" \
    -o "$OUT_LOC" \
    -s 0,1,2,3,4 \
    -c 3 \
    -p 200 \
    -e 5 \
    --use_msa true \
    --need_atom_confidence true 2>&1 | tail -50
  ELAPSED=$(( $(date +%s) - T0 ))
  echo "[$(date -Is)] $PEP done in ${ELAPSED}s"

  NCIF=$(find "$OUT_LOC" -type f \( -name '*.cif' -o -name '*.pdb' \) | wc -l)
  NJS=$(find "$OUT_LOC" -type f -name '*confidence*.json' | wc -l)
  echo "  $PEP: structures=$NCIF confidence_jsons=$NJS"
  [ "$NCIF" -ge 25 ] || { echo "FAIL $PEP: expected >=25 structures, got $NCIF" >&2; exit 1; }
  [ "$NJS" -ge 25 ]  || { echo "FAIL $PEP: expected >=25 confidence JSONs, got $NJS" >&2; exit 1; }

  DEST="$WS/runs/protenix/$PEP"
  mkdir -p "$DEST"
  cp -r "$OUT_LOC"/. "$DEST"/
  cp "$WORK/in/${PEP}.json" "$WORK/in/${PEP}.pep.a3m" "$DEST"/
  echo "elapsed_seconds=$ELAPSED" > "$DEST/timing.txt"
done

echo "PROTENIX_ALL_OK"
