#!/bin/bash
#SBATCH --job-name=tlr4_had
#SBATCH --partition=short
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --time=03:50:00
#SBATCH --output=/scratch/kuhfeldr-TLR4_pose/logs/05_haddock3_%j.log
set -euo pipefail

WS=/scratch/kuhfeldr-TLR4_pose
HAD=/home/kuhfeldr/haddock3-env/bin/haddock3
PEP=${PEP:-LF10}
NCORES=${SLURM_CPUS_PER_TASK:-32}
SEED=917

LOCAL="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/tlr4_had_${PEP}_${SLURM_JOB_ID}"
trap 'rm -rf "$LOCAL"' EXIT
mkdir -p "$LOCAL/stage"

echo "[$(date -Is)] host=$(hostname) peptide=$PEP ncores=$NCORES (blind ranair)"
cp "$WS/inputs/receptor/tlr4_md2_haddock.pdb" "$LOCAL/stage/receptor.pdb"
cp "$WS/inputs/conformers/ensemble/${PEP}.pdb" "$LOCAL/stage/peptide.pdb"

RUNDIR="$LOCAL/run_${PEP}"
cat > "$LOCAL/run.cfg" <<CFGEOF
run_dir = "$RUNDIR"
mode = "local"
ncores = $NCORES
clean = true
postprocess = true

molecules = [
    "$LOCAL/stage/receptor.pdb",
    "$LOCAL/stage/peptide.pdb"
    ]

[topoaa]
autohis = true
[topoaa.mol2]
charged_nter = true
charged_cter = true

# True blind ab initio docking across the entire TLR4-MD-2 heterodimer surface
[rigidbody]
ranair = true
sampling = 1000
tolerance = 20
iniseed = $SEED

[seletop]
select = 150

[flexref]
tolerance = 40
iniseed = $SEED

[emref]
tolerance = 40
CFGEOF

T0=$(date +%s)
"$HAD" "$LOCAL/run.cfg" > "$LOCAL/haddock.log" 2>&1 || true
ELAPSED=$(( $(date +%s) - T0 ))

NDONE=$( { ls "$RUNDIR"/*emref/*.pdb "$RUNDIR"/*emref/*.pdb.gz 2>/dev/null || true; } | wc -l )
NRIGID=$( { ls "$RUNDIR"/*rigidbody/*.pdb "$RUNDIR"/*rigidbody/*.pdb.gz 2>/dev/null || true; } | wc -l )
NFLEX=$(  { ls "$RUNDIR"/*flexref/*.pdb "$RUNDIR"/*flexref/*.pdb.gz 2>/dev/null || true; } | wc -l )
echo "[$(date -Is)] HADDOCK3 finished in ${ELAPSED}s: rigidbody=$NRIGID flexref=$NFLEX emref=$NDONE"
tail -20 "$LOCAL/haddock.log"

if [ "$NDONE" -lt 20 ]; then
  echo "FAIL: only $NDONE emref models" >&2
  sed -n '1,120p' "$LOCAL/haddock.log" >&2
  exit 1
fi

DEST="$WS/runs/haddock/$PEP"
mkdir -p "$DEST"
cp "$LOCAL/haddock.log" "$LOCAL/run.cfg" "$DEST/"
# Copy emref stage models + HADDOCK scores (tarball full run for compactness)
tar -C "$RUNDIR" -czf "$DEST/emref_models.tar.gz" $(cd "$RUNDIR" && ls -d *emref)
echo "elapsed_seconds=$ELAPSED" > "$DEST/timing.txt"
echo "HADDOCK3_OK peptide=$PEP emref=$NDONE"
