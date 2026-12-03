#!/bin/bash
#SBATCH --job-name=tlr4_vina
#SBATCH --partition=short
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/kuhfeldr-TLR4_pose/logs/06_vina_%j.log
set -euo pipefail

WS=/scratch/kuhfeldr-TLR4_pose
VINA=/scratch/kuhfeldr-Kuhfeld_temp/AutoDock/opt/vina
REC="$WS/inputs/receptor/tlr4_md2_3fxi.pdbqt"

WORK="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/tlr4_vina_${SLURM_JOB_ID}"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$WORK"

echo "[$(date -Is)] host=$(hostname)"
"$VINA" --version | head -1

# Read box parameters & assert receptor sentinel frame
read -r CX CY CZ SX SY SZ < <(python3 - "$WS/inputs/receptor/pocket_box.json" "$REC" <<'PY'
import json, sys
box = json.load(open(sys.argv[1]))
rec = sys.argv[2]
seen = {}
for ln in open(rec):
    if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
        seen[(ln[21], int(ln[22:26]))] = (ln[17:20].strip(), float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
for k, (x, y, z) in box["sentinels_ca"].items():
    ch, rnum, rname = k.split(":")
    got = seen.get((ch, int(rnum)))
    assert got is not None and got[0] == rname, f"Sentinel {k} mismatch: {got}"
    assert max(abs(got[1]-x), abs(got[2]-y), abs(got[3]-z)) < 0.05, f"Sentinel {k} shifted"
vb = box["vina_box"]
print(vb["center_x"], vb["center_y"], vb["center_z"], vb["size_x"], vb["size_y"], vb["size_z"])
PY
)
echo "Box verified: center=($CX,$CY,$CZ) size=($SX,$SY,$SZ)"

for PEP in LF10; do
  echo "================ AutoDock Vina 1.2.5: $PEP ================"
  LIG="$WS/inputs/ligand_pdbqt/${PEP}.pdbqt"
  WPEP="$WORK/$PEP"
  mkdir -p "$WPEP"

  run_one() {
    local tag="$1"; shift
    "$VINA" --receptor "$REC" --ligand "$LIG" \
      --center_x "$CX" --center_y "$CY" --center_z "$CZ" \
      --size_x "$SX" --size_y "$SY" --size_z "$SZ" \
      --exhaustiveness 32 --num_modes 20 --energy_range 10 --cpu 4 \
      "$@" --out "$WPEP/${tag}.pdbqt" > "$WPEP/${tag}.log" 2>&1
    echo "  $PEP $tag rc=$?"
  }
  export -f run_one
  export VINA REC LIG WPEP CX CY CZ SX SY SZ

  T0=$(date +%s)
  {
    echo "seed1 --seed 1"
    echo "seed2 --seed 2"
    echo "seed3 --seed 3"
    echo "randomize --seed 1 --randomize_only"
  } | xargs -P 4 -L 1 bash -c 'run_one $0 ${@:1}'
  ELAPSED=$(( $(date +%s) - T0 ))
  echo "[$(date -Is)] $PEP Vina finished in ${ELAPSED}s"

  for tag in seed1 seed2 seed3; do
    NM=$(grep -c '^MODEL' "$WPEP/${tag}.pdbqt" || true)
    echo -n "  $tag (n=$NM): "
    grep -h '^REMARK VINA RESULT' "$WPEP/${tag}.pdbqt" | head -5 | awk '{printf "%s ", $4}'
    echo
    [ "$NM" -ge 1 ] || { echo "FAIL $PEP $tag produced 0 poses" >&2; exit 1; }
  done

  DEST="$WS/runs/vina/$PEP"
  mkdir -p "$DEST"
  cp "$WPEP"/*.pdbqt "$WPEP"/*.log "$DEST"/
  echo "elapsed_seconds=$ELAPSED" > "$DEST/timing.txt"
done

echo "VINA_ALL_OK"
