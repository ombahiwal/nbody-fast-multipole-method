#!/bin/bash

set -euo pipefail

# Caveats benchmark: accuracy matching + sampling notes + method parity
# Output: benchmark/caveats/<timestamp>/

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    cat <<USAGE
Usage: benchmark_2.sh [file] [n] [sample] [seed]
Defaults: file=data/scenario2_300000.csv n=2000 sample=500 seed=42
Env overrides:
  FMM_P_LIST="3 4 5 6"           FMM_LEAF_LIST="64 100 200"
  FMM_DEPTH=-1                   FMM_NEAR_RADIUS=1
  BH_THETA_LIST="0.7 0.9 1.05 1.2 1.4"
  ADAPTIVE_THETA_LIST="0.6 0.8 1.0"
  REF_P=4                         REF_LEAF=100
  OUTDIR=benchmark/caveats/<timestamp>
USAGE
    exit 0
fi

# Resolve project root
if [ -n "${SLURM_SUBMIT_DIR:-}" ]; then
    PROJECT_ROOT="$SLURM_SUBMIT_DIR"
elif [ -n "${BASH_SOURCE[0]:-}" ]; then
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    PROJECT_ROOT="$(cd "$SCRIPT_DIR" && pwd)"
else
    PROJECT_ROOT="$(pwd)"
fi

cd "$PROJECT_ROOT" || {
    echo "Error: Cannot change to project root directory: $PROJECT_ROOT" >&2
    exit 1
}

if [ ! -f "CMakeLists.txt" ]; then
    echo "Error: Must run from project root directory" >&2
    exit 1
fi

FILE=${1:-"data/scenario2_300000.csv"}
N=${2:-"2000"}
SAMPLE=${3:-"500"}
SEED=${4:-"42"}

if [[ "$FILE" != /* ]]; then
    FILE="$PROJECT_ROOT/$FILE"
fi
if [ ! -f "$FILE" ]; then
    echo "Error: Input file not found: $FILE" >&2
    exit 1
fi

FMM_P_LIST=(${FMM_P_LIST:-"3 4 5 6"})
FMM_LEAF_LIST=(${FMM_LEAF_LIST:-"64 100 200"})
FMM_DEPTH=${FMM_DEPTH:-"-1"}
FMM_NEAR_RADIUS=${FMM_NEAR_RADIUS:-"1"}
BH_THETA_LIST=(${BH_THETA_LIST:-"0.7 0.9 1.05 1.2 1.4"})
ADAPTIVE_THETA_LIST=(${ADAPTIVE_THETA_LIST:-"0.6 0.8 1.0"})
REF_P=${REF_P:-"4"}
REF_LEAF=${REF_LEAF:-"100"}
SOFTENING=${SOFTENING:-"1e-11"}

# Output directory
if [ -n "${OUTDIR:-}" ]; then
    OUTDIR="$OUTDIR"
else
    timestamp=$(date +%Y%m%d_%H%M%S)
    OUTDIR="$PROJECT_ROOT/benchmark/caveats/$timestamp"
fi
mkdir -p "$OUTDIR/logs"

find_exe() {
    local name="$1"
    local candidates=(
        "$PROJECT_ROOT/build-release/$name"
        "$PROJECT_ROOT/build/$name"
        "$PROJECT_ROOT/build-debug/$name"
    )
    for c in "${candidates[@]}"; do
        if [ -x "$c" ]; then
            echo "$c"
            return 0
        fi
    done
    return 1
}

VALIDATE_BIN=$(find_exe validate_fmm || true)
if [ -z "$VALIDATE_BIN" ]; then
    echo "Error: validate_fmm not found. Build first." >&2
    exit 1
fi

extract_error_triplet() {
    local method="$1"
    local file="$2"
    python3 - "$method" "$file" <<'PY'
import re
import sys
method = sys.argv[1]
text = open(sys.argv[2], 'r', encoding='utf-8', errors='ignore').read()
if method == 'bh':
    pattern = r"BH\s*: mean .*?= ([0-9.eE+-]+), max = ([0-9.eE+-]+), mean abs = ([0-9.eE+-]+)"
else:
    pattern = r"FMM: mean .*?= ([0-9.eE+-]+), max = ([0-9.eE+-]+), mean abs = ([0-9.eE+-]+)"
m = re.search(pattern, text)
if not m:
    print("na,na,na")
else:
    print(f"{m.group(1)},{m.group(2)},{m.group(3)}")
PY
}

uniform_csv="$OUTDIR/uniform_fmm_errors.csv"
adaptive_csv="$OUTDIR/adaptive_fmm_errors.csv"
bh_csv="$OUTDIR/bh_errors.csv"

printf "p,leaf,depth,near,mean_rel,max_rel,mean_abs\n" > "$uniform_csv"
printf "adaptive_theta,p,leaf,depth,near,mean_rel,max_rel,mean_abs\n" > "$adaptive_csv"
printf "theta,mean_rel,max_rel,mean_abs\n" > "$bh_csv"

# Uniform FMM sweep
for p in "${FMM_P_LIST[@]}"; do
    for leaf in "${FMM_LEAF_LIST[@]}"; do
        log="$OUTDIR/logs/uniform_p${p}_leaf${leaf}.log"
        OMP_NUM_THREADS=1 "$VALIDATE_BIN" --csv "$FILE" --n "$N" --sample "$SAMPLE" \
            --p "$p" --leaf "$leaf" --depth "$FMM_DEPTH" --near-radius "$FMM_NEAR_RADIUS" \
            --softening "$SOFTENING" --seed "$SEED" > "$log" 2>&1 || true
        triplet=$(extract_error_triplet fmm "$log")
        echo "$p,$leaf,$FMM_DEPTH,$FMM_NEAR_RADIUS,$triplet" >> "$uniform_csv"
    done
done

# Adaptive FMM sweep
for theta in "${ADAPTIVE_THETA_LIST[@]}"; do
    log="$OUTDIR/logs/adaptive_theta${theta}.log"
    OMP_NUM_THREADS=1 "$VALIDATE_BIN" --csv "$FILE" --n "$N" --sample "$SAMPLE" \
        --p "$REF_P" --leaf "$REF_LEAF" --depth "$FMM_DEPTH" --near-radius "$FMM_NEAR_RADIUS" \
        --softening "$SOFTENING" --seed "$SEED" --adaptive --adaptive-theta "$theta" > "$log" 2>&1 || true
    triplet=$(extract_error_triplet fmm "$log")
    echo "$theta,$REF_P,$REF_LEAF,$FMM_DEPTH,$FMM_NEAR_RADIUS,$triplet" >> "$adaptive_csv"
done

# Barnes-Hut sweep
for theta in "${BH_THETA_LIST[@]}"; do
    log="$OUTDIR/logs/bh_theta${theta}.log"
    OMP_NUM_THREADS=1 "$VALIDATE_BIN" --csv "$FILE" --n "$N" --sample "$SAMPLE" \
        --p "$REF_P" --leaf "$REF_LEAF" --depth "$FMM_DEPTH" --near-radius "$FMM_NEAR_RADIUS" \
        --softening "$SOFTENING" --seed "$SEED" --bh-compare --theta "$theta" > "$log" 2>&1 || true
    triplet=$(extract_error_triplet bh "$log")
    echo "$theta,$triplet" >> "$bh_csv"
done

# Find closest matches to the reference uniform config
REF_P="$REF_P" REF_LEAF="$REF_LEAF" N="$N" SAMPLE="$SAMPLE" SEED="$SEED" OUTDIR="$OUTDIR" python3 - <<'PY'
import csv
import math
import os
from pathlib import Path

outdir = Path(os.environ["OUTDIR"])
ref_p = int(os.environ["REF_P"])
ref_leaf = int(os.environ["REF_LEAF"])

uniform = []
with (outdir / "uniform_fmm_errors.csv").open() as f:
    reader = csv.DictReader(f)
    for row in reader:
        try:
            row["mean_rel"] = float(row["mean_rel"])
        except Exception:
            row["mean_rel"] = math.nan
        uniform.append(row)

ref = None
for row in uniform:
    if int(row["p"]) == ref_p and int(row["leaf"]) == ref_leaf:
        ref = row
        break

if ref is None:
    ref = min(uniform, key=lambda r: r["mean_rel"] if not math.isnan(r["mean_rel"]) else float("inf"))

ref_err = ref["mean_rel"]

bh_rows = []
with (outdir / "bh_errors.csv").open() as f:
    reader = csv.DictReader(f)
    for row in reader:
        try:
            row["mean_rel"] = float(row["mean_rel"])
        except Exception:
            row["mean_rel"] = math.nan
        bh_rows.append(row)

ad_rows = []
with (outdir / "adaptive_fmm_errors.csv").open() as f:
    reader = csv.DictReader(f)
    for row in reader:
        try:
            row["mean_rel"] = float(row["mean_rel"])
        except Exception:
            row["mean_rel"] = math.nan
        ad_rows.append(row)

bh_best = min(bh_rows, key=lambda r: abs(r["mean_rel"] - ref_err) if not math.isnan(r["mean_rel"]) else float("inf"))
ad_best = min(ad_rows, key=lambda r: abs(r["mean_rel"] - ref_err) if not math.isnan(r["mean_rel"]) else float("inf"))

summary = outdir / "summary.md"
summary.write_text(
    "# Caveats Benchmark Summary\n\n"
    f"Reference uniform FMM: p={ref['p']} leaf={ref['leaf']} (mean rel err={ref_err:.3e})\n\n"
    f"Closest BH theta: {bh_best['theta']} (mean rel err={bh_best['mean_rel']:.3e})\n"
    f"Closest adaptive theta: {ad_best['adaptive_theta']} (mean rel err={ad_best['mean_rel']:.3e})\n\n"
    "## Caveats Addressed\n"
    "- Accuracy matching: selects BH/adaptive parameters closest to uniform reference error.\n"
    f"- Sampling caveat: errors computed on N={os.environ['N']} bodies with sample={os.environ['SAMPLE']} and seed={os.environ['SEED']}.\n"
    "- Same dataset and softening used across methods.\n\n"
    "See CSVs for full sweeps:\n"
    "- uniform_fmm_errors.csv\n"
    "- adaptive_fmm_errors.csv\n"
    "- bh_errors.csv\n"
)
PY

cat <<EOT
Caveats benchmark complete.
Output: $OUTDIR
- uniform_fmm_errors.csv
- adaptive_fmm_errors.csv
- bh_errors.csv
- summary.md
EOT

if command -v python3 >/dev/null 2>&1; then
    OUTDIR="$OUTDIR" python3 - <<'PY' || true
import csv
import os
from pathlib import Path

outdir = Path(os.environ["OUTDIR"])
plot_dir = outdir / "plots"
plot_dir.mkdir(parents=True, exist_ok=True)

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception:
    print("Warning: matplotlib not available; skipping plots.")
    raise SystemExit(0)

def read_csv(path):
    rows = []
    if not path.exists():
        return rows
    with path.open() as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)
    return rows

def to_float(v):
    try:
        return float(v)
    except Exception:
        return None

# Uniform: plot mean_rel vs leaf for each p
uniform_rows = read_csv(outdir / "uniform_fmm_errors.csv")
if uniform_rows:
    series = {}
    for r in uniform_rows:
        p = r.get("p")
        leaf = to_float(r.get("leaf"))
        mean_rel = to_float(r.get("mean_rel"))
        if p is None or leaf is None or mean_rel is None:
            continue
        series.setdefault(p, []).append((leaf, mean_rel))
    if series:
        fig, ax = plt.subplots(figsize=(6.8, 4.6), dpi=150)
        for p, pts in sorted(series.items(), key=lambda x: int(x[0])):
            pts_sorted = sorted(pts, key=lambda x: x[0])
            ax.plot([x for x, _ in pts_sorted], [y for _, y in pts_sorted], marker="o", label=f"p={p}")
        ax.set_xlabel("leaf")
        ax.set_ylabel("mean relative error")
        ax.set_title("Uniform FMM: mean error vs leaf")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(plot_dir / "uniform_mean_error_vs_leaf.png", dpi=200)
        plt.close(fig)

# Adaptive: mean_rel vs adaptive_theta
adaptive_rows = read_csv(outdir / "adaptive_fmm_errors.csv")
if adaptive_rows:
    pts = []
    for r in adaptive_rows:
        theta = to_float(r.get("adaptive_theta"))
        mean_rel = to_float(r.get("mean_rel"))
        if theta is None or mean_rel is None:
            continue
        pts.append((theta, mean_rel))
    if pts:
        pts_sorted = sorted(pts, key=lambda x: x[0])
        fig, ax = plt.subplots(figsize=(6.8, 4.6), dpi=150)
        ax.plot([x for x, _ in pts_sorted], [y for _, y in pts_sorted], marker="o")
        ax.set_xlabel("adaptive theta")
        ax.set_ylabel("mean relative error")
        ax.set_title("Adaptive FMM: mean error vs theta")
        ax.grid(True, alpha=0.3)
        fig.tight_layout()
        fig.savefig(plot_dir / "adaptive_mean_error_vs_theta.png", dpi=200)
        plt.close(fig)

# BH: mean_rel vs theta
bh_rows = read_csv(outdir / "bh_errors.csv")
if bh_rows:
    pts = []
    for r in bh_rows:
        theta = to_float(r.get("theta"))
        mean_rel = to_float(r.get("mean_rel"))
        if theta is None or mean_rel is None:
            continue
        pts.append((theta, mean_rel))
    if pts:
        pts_sorted = sorted(pts, key=lambda x: x[0])
        fig, ax = plt.subplots(figsize=(6.8, 4.6), dpi=150)
        ax.plot([x for x, _ in pts_sorted], [y for _, y in pts_sorted], marker="o")
        ax.set_xlabel("theta")
        ax.set_ylabel("mean relative error")
        ax.set_title("Barnes-Hut: mean error vs theta")
        ax.grid(True, alpha=0.3)
        fig.tight_layout()
        fig.savefig(plot_dir / "bh_mean_error_vs_theta.png", dpi=200)
        plt.close(fig)

print(f"Plots written to: {plot_dir}")
PY
else
    echo "Warning: python3 not found; skipping plots."
fi
