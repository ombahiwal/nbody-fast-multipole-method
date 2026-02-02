#!/usr/bin/env python3

import argparse
import csv
import math
import os
from collections import defaultdict

import matplotlib.pyplot as plt


def read_rows(csv_path):
    rows = []
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)
    return rows


def to_float(value, default=math.nan):
    try:
        return float(value)
    except Exception:
        return default


def to_int(value, default=0):
    try:
        return int(value)
    except Exception:
        return default


def group_by(rows, key_fn):
    groups = defaultdict(list)
    for row in rows:
        groups[key_fn(row)].append(row)
    return groups


def ensure_dir(path):
    os.makedirs(path, exist_ok=True)


def plot_strong_scaling(rows, outdir):
    strong = [r for r in rows if r.get("study") == "scaling" and r.get("mode") == "strong"]
    if not strong:
        return

    groups = group_by(strong, lambda r: (r.get("ranks_per_node"), r.get("threads")))

    plt.figure(figsize=(8, 5))
    for (rpn, threads), grp in groups.items():
        grp_sorted = sorted(grp, key=lambda r: to_int(r.get("total_cores")))
        baseline = grp_sorted[0]
        base_cores = to_int(baseline.get("total_cores"))
        base_time = to_float(baseline.get("eval_ms_median"))
        if not base_cores or math.isnan(base_time) or base_time <= 0:
            continue
        xs = []
        ys = []
        for r in grp_sorted:
            cores = to_int(r.get("total_cores"))
            t = to_float(r.get("eval_ms_median"))
            if cores <= 0 or math.isnan(t) or t <= 0:
                continue
            xs.append(cores)
            ys.append(base_time / t)
        label = f"rpn={rpn}, thr={threads}"
        plt.plot(xs, ys, marker="o", label=label)

    plt.xlabel("Total cores")
    plt.ylabel("Speedup (eval)")
    plt.title("Strong scaling speedup (uniform FMM)")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "strong_speedup.png"), dpi=150)

    plt.figure(figsize=(8, 5))
    for (rpn, threads), grp in groups.items():
        grp_sorted = sorted(grp, key=lambda r: to_int(r.get("total_cores")))
        baseline = grp_sorted[0]
        base_cores = to_int(baseline.get("total_cores"))
        base_time = to_float(baseline.get("eval_ms_median"))
        if not base_cores or math.isnan(base_time) or base_time <= 0:
            continue
        xs = []
        ys = []
        for r in grp_sorted:
            cores = to_int(r.get("total_cores"))
            t = to_float(r.get("eval_ms_median"))
            if cores <= 0 or math.isnan(t) or t <= 0:
                continue
            speedup = base_time / t
            efficiency = speedup / (cores / base_cores)
            xs.append(cores)
            ys.append(efficiency)
        label = f"rpn={rpn}, thr={threads}"
        plt.plot(xs, ys, marker="o", label=label)

    plt.xlabel("Total cores")
    plt.ylabel("Efficiency (eval)")
    plt.title("Strong scaling efficiency (uniform FMM)")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "strong_efficiency.png"), dpi=150)


def plot_weak_scaling(rows, outdir):
    weak = [r for r in rows if r.get("study") == "scaling" and r.get("mode") == "weak"]
    if not weak:
        return

    groups = group_by(weak, lambda r: (r.get("ranks_per_node"), r.get("threads")))

    plt.figure(figsize=(8, 5))
    for (rpn, threads), grp in groups.items():
        grp_sorted = sorted(grp, key=lambda r: to_int(r.get("total_cores")))
        xs = []
        ys = []
        for r in grp_sorted:
            cores = to_int(r.get("total_cores"))
            t = to_float(r.get("eval_ms_median"))
            if cores <= 0 or math.isnan(t) or t <= 0:
                continue
            xs.append(cores)
            ys.append(t)
        label = f"rpn={rpn}, thr={threads}"
        plt.plot(xs, ys, marker="o", label=label)

    plt.xlabel("Total cores")
    plt.ylabel("Eval time per step (ms)")
    plt.title("Weak scaling (uniform FMM)")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "weak_time.png"), dpi=150)


def plot_tuning(rows, outdir):
    tuning = [r for r in rows if r.get("study") == "tuning"]
    if not tuning:
        return

    by_param = group_by(tuning, lambda r: r.get("tuning_param"))

    # Leaf sweep
    if "leaf" in by_param:
        data = sorted(by_param["leaf"], key=lambda r: to_int(r.get("leaf")))
        xs = [to_int(r.get("leaf")) for r in data]
        ys = [to_float(r.get("eval_ms_median")) for r in data]
        plt.figure(figsize=(7, 4))
        plt.plot(xs, ys, marker="o")
        plt.xlabel("Leaf size (bodies)")
        plt.ylabel("Eval time per step (ms)")
        plt.title("Tuning: leaf size")
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig(os.path.join(outdir, "tuning_leaf.png"), dpi=150)

    # Order sweep
    if "p" in by_param:
        data = sorted(by_param["p"], key=lambda r: to_int(r.get("p")))
        xs = [to_int(r.get("p")) for r in data]
        ys = [to_float(r.get("eval_ms_median")) for r in data]
        plt.figure(figsize=(7, 4))
        plt.plot(xs, ys, marker="o")
        plt.xlabel("Expansion order p")
        plt.ylabel("Eval time per step (ms)")
        plt.title("Tuning: expansion order")
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig(os.path.join(outdir, "tuning_order.png"), dpi=150)

    # Softening sweep
    if "softening" in by_param:
        data = sorted(by_param["softening"], key=lambda r: to_float(r.get("softening")))
        xs = [to_float(r.get("softening")) for r in data]
        ys = [to_float(r.get("eval_ms_median")) for r in data]
        plt.figure(figsize=(7, 4))
        plt.plot(xs, ys, marker="o")
        plt.xlabel("Softening (AU)")
        plt.ylabel("Eval time per step (ms)")
        plt.title("Tuning: softening")
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig(os.path.join(outdir, "tuning_softening.png"), dpi=150)


def main():
    parser = argparse.ArgumentParser(description="Plot uniform FMM benchmark results")
    parser.add_argument("--csv", required=True, help="Path to results.csv")
    parser.add_argument("--outdir", required=True, help="Output directory for plots")
    args = parser.parse_args()

    ensure_dir(args.outdir)
    rows = read_rows(args.csv)

    plot_strong_scaling(rows, args.outdir)
    plot_weak_scaling(rows, args.outdir)
    plot_tuning(rows, args.outdir)


if __name__ == "__main__":
    main()
