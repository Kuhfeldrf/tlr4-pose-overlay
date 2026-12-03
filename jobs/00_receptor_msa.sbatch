#!/bin/bash
#SBATCH --job-name=tlr4_msa
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/kuhfeldr-TLR4_pose/logs/00_receptor_msa_%j.log
set -euo pipefail

WS=/scratch/kuhfeldr-TLR4_pose
CF=/scratch/kuhfeldr-Kuhfeld_temp/localcolabfold
export LD_LIBRARY_PATH="$CF/colabfold-conda/lib:${LD_LIBRARY_PATH:-}"
export PYTHONUNBUFFERED=1
export JAX_PLATFORMS=cpu

OUT="$WS/inputs/a3m"
mkdir -p "$OUT/tlr4_raw" "$OUT/md2_raw"

echo "[$(date -Is)] host=$(hostname) fetching TLR4 (601 aa) and MD-2 (140 aa) MSAs"

"$CF/colabfold-conda/bin/colabfold_batch" \
  --msa-only \
  --msa-mode mmseqs2_uniref_env \
  "$WS/inputs/receptor/tlr4_chainA.fasta" \
  "$OUT/tlr4_raw"

"$CF/colabfold-conda/bin/colabfold_batch" \
  --msa-only \
  --msa-mode mmseqs2_uniref_env \
  "$WS/inputs/receptor/md2_chainC.fasta" \
  "$OUT/md2_raw"

# Copy canonical top-level a3m files (never _env/ intermediates!) and assert quality
cp "$OUT/tlr4_raw"/*.a3m "$OUT/tlr4_chainA.a3m"
cp "$OUT/md2_raw"/*.a3m "$OUT/md2_chainC.a3m"

python3 - "$OUT/tlr4_chainA.a3m" "$WS/inputs/receptor/tlr4_chainA.fasta" \
          "$OUT/md2_chainC.a3m"  "$WS/inputs/receptor/md2_chainC.fasta" <<'PY'
import sys
from pathlib import Path

for a3m_p, fa_p in [(Path(sys.argv[1]), Path(sys.argv[2])), (Path(sys.argv[3]), Path(sys.argv[4]))]:
    ref = "".join(ln.strip() for ln in fa_p.read_text().splitlines() if ln.strip() and not ln.startswith(">"))
    lines = [ln.strip() for ln in a3m_p.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
    nseq = sum(1 for ln in lines if ln.startswith(">"))
    assert nseq >= 100, f"{a3m_p}: only {nseq} sequences"
    q_buf = []
    seen = False
    for ln in lines:
        if ln.startswith(">"):
            if seen: break
            seen = True
        else:
            q_buf.append(ln)
    q = "".join(c for c in "".join(q_buf) if c.isupper())
    assert q == ref, f"{a3m_p}: query mismatch ({len(q)} vs {len(ref)})"
    print(f"OK {a3m_p.name}: n_seq={nseq}, query_len={len(q)}")
PY

( cd "$OUT" && sha256sum tlr4_chainA.a3m md2_chainC.a3m | tee SHA256SUMS )
echo "TLR4_MSA_OK"
