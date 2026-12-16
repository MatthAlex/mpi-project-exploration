#!/bin/bash
#SBATCH --job-name=mpi-cart-regression-benchmark
#SBATCH --output=%x.%j.out
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --partition=<partition>
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:30:00

set -euo pipefail

module load GCC/14.3.0
module load OpenMPI/5.0.7

# Paths to the two git worktrees
MASTER_DIR="${MASTER_DIR:-$PWD}"
FEATURE_DIR="${FEATURE_DIR:-$PWD/../lib_mpi_cart-feature}"

# --- provenance ---
echo "node=$(hostname) date=$(date -u +%FT%TZ)"
mpif90 --version | head -1
fpm --version
echo "master_sha=$(git -C "$MASTER_DIR" rev-parse --short HEAD)"
echo "feature_sha=$(git -C "$FEATURE_DIR" rev-parse --short HEAD)"

OUT="$PWD/ab_${SLURM_JOB_ID}.csv"
echo "branch,ranks,rep,max_wall_s,faces_csum_r,full_csum_r,faces_csum_i,full_csum_i" > "$OUT"

# --- build both worktrees (once, on the node) ---
(cd "$MASTER_DIR" && fpm install --compiler mpif90 --profile release \
  --flag "-cpp" --prefix "$PWD/opt_ab" > "$SLURM_SUBMIT_DIR/build_master.log" 2>&1)

(cd "$FEATURE_DIR" && fpm install --compiler mpif90 --profile release \
  --flag "-cpp -DUSE_HALO_HANDLE" --prefix "$PWD/opt_ab" > "$SLURM_SUBMIT_DIR/build_feature.log" 2>&1)

BIN_MASTER="$MASTER_DIR/opt_ab/bin/bench_ab"
BIN_FEATURE="$FEATURE_DIR/opt_ab/bin/bench_ab"

run_one() { # $1=bin $2=branch $3=ranks $4=rep
  echo "=== BEGIN branch=$2 ranks=$3 rep=$4 ==="
  out=$(mpirun -np="$3" "$1")
  echo "$out"
  echo "=== END branch=$2 ranks=$3 rep=$4 ==="
  echo "$out" | awk -v b="$2" -v n="$3" -v r="$4" '
    /MAX_WALL_TIME:/ { t=$2 }
    /FACES_CSUM_R:/  { fr=$2 }
    /FULL_CSUM_R:/   { ar=$2 }
    /FACES_CSUM_I:/  { fi=$2 }
    /FULL_CSUM_I:/   { ai=$2 }
    END {
      if (t=="" || fr=="" || fi=="") { print "PARSE FAILED" > "/dev/stderr"; exit 1 }
      print b","n","r","t","fr","ar","fi","ai
    }' >> "$OUT"
}

# Start at 8 ranks (2x2x2) so all 6 faces, 12 edges, and 8 corners are exercised
for np in 8 16 32 64; do
  for rep in 1 2 3; do
    run_one "$BIN_MASTER"  "master"  "$np" "$rep"
    run_one "$BIN_FEATURE" "feature" "$np" "$rep"
  done
done

# Fail loud if face-only checksums diverge between master and feature
awk -F, '
  NR == 1 { next }
  {
    key = $2
    if ($1 == "master")  { mr[key] = $5; mi[key] = $7 }
    if ($1 == "feature") { fr[key] = $5; fi[key] = $7 }
  }
  END {
    bad = 0
    for (k in mr) {
      if (mr[k] != fr[k] || mi[k] != fi[k]) {
        printf "REGRESSION at ranks=%s: master=(%s,%s) feature=(%s,%s)\n", k, mr[k], mi[k], fr[k], fi[k] > "/dev/stderr"
        bad = 1
      }
    }
    if (bad) exit 1
    print "Face checksums match across all rank counts."
  }' "$OUT"

echo "wrote $OUT"

SUMMARY="$PWD/ab_summary_${SLURM_JOB_ID}.csv"
awk -F, '
  NR == 1 { next }
  {
    b = $1; n = $2; t = $4 + 0
    key = b "," n
    sum[key] += t
    cnt[key]++
    if (!(key in min) || t < min[key]) min[key] = t
    ranks[n] = 1
  }
  END {
    print "ranks,master_min_s,feature_min_s,speedup_min,master_mean_s,feature_mean_s,speedup_mean"
    for (n in ranks) {
      km = "master," n; kf = "feature," n
      m_min = min[km]; f_min = min[kf]
      m_avg = sum[km] / cnt[km]; f_avg = sum[kf] / cnt[kf]
      printf "%s,%.4f,%.4f,%.3fx,%.4f,%.4f,%.3fx\n",
        n, m_min, f_min, m_min / f_min, m_avg, f_avg, m_avg / f_avg
    }
  }' "$OUT" | sort -t, -k1,1n | tee "$SUMMARY"

echo "wrote $SUMMARY"
