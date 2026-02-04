#!/usr/bin/env python3
"""
Compare Barnes-Hut vs FMM benchmark outputs and plot overlayed runtimes.
If the FMM directory contains uniform/adaptive split files, plot three curves.

Usage:
    python3 benchmark/plot_compare_methods.py --bh <bh_dir> --fmm <fmm_dir> [--out <output_png>]
    python3 benchmark/plot_compare_methods.py --bh <bh_dir> --fmm <fmm_dir> --out-dir <dir>
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Optional, Tuple

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def load_meta(benchmark_dir: Path) -> dict:
    meta_path = benchmark_dir / "benchmark_meta.json"
    if not meta_path.exists():
        return {}
    try:
        return json.loads(meta_path.read_text(encoding="utf-8"))
    except Exception:
        return {}


def load_table(path: Path) -> Optional[np.ndarray]:
    if not path.exists():
        return None
    try:
        data = np.genfromtxt(
            path,
            skip_header=1,
            invalid_raise=False,
            filling_values=np.nan,
        )
        if data.ndim == 1:
            data = data.reshape(1, -1)
        return data
    except Exception:
        return None


def extract_xy(data: Optional[np.ndarray], x_idx: int, y_idx: int) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    if data is None or data.shape[1] <= max(x_idx, y_idx):
        return None
    x = data[:, x_idx]
    y = data[:, y_idx]
    mask = ~np.isnan(x) & ~np.isnan(y)
    if not mask.any():
        return None
    x = x[mask]
    y = y[mask]
    order = np.argsort(x)
    return x[order], y[order]


def format_label(meta: dict, fallback: str) -> str:
    method = str(meta.get("method", fallback)).upper()
    accuracy_label = meta.get("accuracy_label")
    accuracy_value = meta.get("accuracy_value")
    if accuracy_label is not None and accuracy_value is not None:
        return f"{method} ({accuracy_label}={accuracy_value})"
    return method


def annotate_missing(ax: plt.Axes, message: str) -> None:
    ax.text(0.5, 0.5, message, ha="center", va="center", fontsize=11, transform=ax.transAxes)
    ax.set_axis_off()


def load_accuracy_xy(benchmark_dir: Path, prefer_order: bool) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    candidates = ["data_order.dat", "data_theta.dat"] if prefer_order else ["data_theta.dat", "data_order.dat"]
    for name in candidates:
        data = load_table(benchmark_dir / name)
        xy = extract_xy(data, 0, 1)
        if xy is not None:
            return xy
    return None


def plot_overlay(
    ax: plt.Axes,
    bh_xy: Optional[Tuple[np.ndarray, np.ndarray]],
    fmm_uniform_xy: Optional[Tuple[np.ndarray, np.ndarray]],
    fmm_adaptive_xy: Optional[Tuple[np.ndarray, np.ndarray]],
    bh_label: str,
    fmm_uniform_label: str,
    fmm_adaptive_label: Optional[str],
    xlabel: str,
    ylabel: str,
    title: str,
    xscale: Optional[str] = None,
    yscale: Optional[str] = None,
) -> None:
    if bh_xy is None and fmm_uniform_xy is None and fmm_adaptive_xy is None:
        annotate_missing(ax, "No data")
        return
    if bh_xy is not None:
        ax.plot(bh_xy[0], bh_xy[1], "o-", linewidth=2.2, color="#1f77b4", label=bh_label)
    if fmm_uniform_xy is not None:
        ax.plot(fmm_uniform_xy[0], fmm_uniform_xy[1], "s--", linewidth=2.2, color="#d62728",
                label=fmm_uniform_label)
    if fmm_adaptive_xy is not None:
        ax.plot(fmm_adaptive_xy[0], fmm_adaptive_xy[1], "D-.", linewidth=2.2, color="#2ca02c",
                label=fmm_adaptive_label or "FMM adaptive")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontweight="bold")
    if xscale:
        ax.set_xscale(xscale)
    if yscale:
        ax.set_yscale(yscale)
    ax.grid(True, which="both", linestyle="--", alpha=0.35)
    ax.legend(fontsize=9, loc="best")


def save_single_plot(
    out_path: Path,
    bh_xy: Optional[Tuple[np.ndarray, np.ndarray]],
    fmm_uniform_xy: Optional[Tuple[np.ndarray, np.ndarray]],
    fmm_adaptive_xy: Optional[Tuple[np.ndarray, np.ndarray]],
    bh_label: str,
    fmm_uniform_label: str,
    fmm_adaptive_label: Optional[str],
    xlabel: str,
    ylabel: str,
    title: str,
    xscale: Optional[str] = None,
    yscale: Optional[str] = None,
) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 5.2), dpi=150)
    plot_overlay(
        ax,
        bh_xy,
        fmm_uniform_xy,
        fmm_adaptive_xy,
        bh_label,
        fmm_uniform_label,
        fmm_adaptive_label,
        xlabel=xlabel,
        ylabel=ylabel,
        title=title,
        xscale=xscale,
        yscale=yscale,
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Compare Barnes-Hut vs FMM benchmark results.")
    parser.add_argument("--bh", required=True, help="Benchmark directory for Barnes-Hut.")
    parser.add_argument("--fmm", required=True, help="Benchmark directory for FMM.")
    parser.add_argument("--out", help="Output PNG path (default: ./plot_compare_methods.png).")
    parser.add_argument("--out-dir", help="Directory to write separate comparison plots.")
    parser.add_argument(
        "--separate",
        action="store_true",
        help="Write separate plots in addition to the combined figure.",
    )
    args = parser.parse_args()

    bh_dir = Path(args.bh).expanduser().resolve()
    fmm_dir = Path(args.fmm).expanduser().resolve()
    if not bh_dir.is_dir():
        print(f"Error: Barnes-Hut directory not found: {bh_dir}")
        return 1
    if not fmm_dir.is_dir():
        print(f"Error: FMM directory not found: {fmm_dir}")
        return 1

    out_path = Path(args.out).expanduser().resolve() if args.out else Path.cwd() / "plot_compare_methods.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    out_dir: Optional[Path]
    if args.out_dir:
        out_dir = Path(args.out_dir).expanduser().resolve()
    elif args.separate:
        out_dir = out_path.parent
    else:
        out_dir = None
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)

    bh_meta = load_meta(bh_dir)
    fmm_meta = load_meta(fmm_dir)
    bh_label = format_label(bh_meta, "BH")

    fmm_order = fmm_meta.get("fmm_order")
    fmm_theta = fmm_meta.get("fmm_adaptive_theta")
    fmm_uniform_label = f"FMM uniform (p={fmm_order})" if fmm_order is not None else "FMM uniform"
    if fmm_order is not None and fmm_theta is not None:
        fmm_adaptive_label = f"FMM adaptive (p={fmm_order}, theta={fmm_theta})"
    else:
        fmm_adaptive_label = "FMM adaptive"

    bh_bodies = extract_xy(load_table(bh_dir / "data_bodies.dat"), 0, 3)
    fmm_bodies_uniform = extract_xy(load_table(fmm_dir / "data_bodies_uniform.dat"), 0, 3)
    fmm_bodies_adaptive = extract_xy(load_table(fmm_dir / "data_bodies_adaptive.dat"), 0, 3)
    if fmm_bodies_uniform is None and fmm_bodies_adaptive is None:
        fmm_bodies_uniform = extract_xy(load_table(fmm_dir / "data_bodies.dat"), 0, 3)

    bh_threads = extract_xy(load_table(bh_dir / "data_threads.dat"), 1, 2)
    fmm_threads_uniform = extract_xy(load_table(fmm_dir / "data_threads_uniform.dat"), 1, 2)
    fmm_threads_adaptive = extract_xy(load_table(fmm_dir / "data_threads_adaptive.dat"), 1, 2)
    if fmm_threads_uniform is None and fmm_threads_adaptive is None:
        fmm_threads_uniform = extract_xy(load_table(fmm_dir / "data_threads.dat"), 1, 2)

    bh_nodes = extract_xy(load_table(bh_dir / "data_nodes.dat"), 1, 2)
    fmm_nodes_uniform = extract_xy(load_table(fmm_dir / "data_nodes_uniform.dat"), 1, 2)
    fmm_nodes_adaptive = extract_xy(load_table(fmm_dir / "data_nodes_adaptive.dat"), 1, 2)
    if fmm_nodes_uniform is None and fmm_nodes_adaptive is None:
        fmm_nodes_uniform = extract_xy(load_table(fmm_dir / "data_nodes.dat"), 1, 2)

    bh_prefer_order = str(bh_meta.get("method", "")).lower() == "fmm" or str(bh_meta.get("accuracy_label", "")).lower() == "order"
    fmm_prefer_order = str(fmm_meta.get("method", "")).lower() == "fmm" or str(fmm_meta.get("accuracy_label", "")).lower() == "order"
    bh_acc = load_accuracy_xy(bh_dir, bh_prefer_order)
    fmm_acc_uniform = extract_xy(load_table(fmm_dir / "data_order_uniform.dat"), 0, 1)
    fmm_acc_adaptive = extract_xy(load_table(fmm_dir / "data_order_adaptive.dat"), 0, 1)
    if fmm_acc_uniform is None and fmm_acc_adaptive is None:
        fmm_acc_uniform = load_accuracy_xy(fmm_dir, fmm_prefer_order)

    fig, axes = plt.subplots(2, 2, figsize=(14, 10), dpi=150)

    plot_overlay(
        axes[0, 0],
        bh_bodies,
        fmm_bodies_uniform,
        fmm_bodies_adaptive,
        bh_label,
        fmm_uniform_label,
        fmm_adaptive_label,
        xlabel="Bodies",
        ylabel="Simulation time [s]",
        title="Runtime vs Bodies",
        xscale="log",
        yscale="log",
    )

    plot_overlay(
        axes[0, 1],
        bh_threads,
        fmm_threads_uniform,
        fmm_threads_adaptive,
        bh_label,
        fmm_uniform_label,
        fmm_adaptive_label,
        xlabel="OpenMP threads",
        ylabel="Simulation time [s]",
        title="Runtime vs Threads",
    )

    plot_overlay(
        axes[1, 0],
        bh_nodes,
        fmm_nodes_uniform,
        fmm_nodes_adaptive,
        bh_label,
        fmm_uniform_label,
        fmm_adaptive_label,
        xlabel="MPI nodes",
        ylabel="Simulation time [s]",
        title="Runtime vs Nodes",
    )

    plot_overlay(
        axes[1, 1],
        bh_acc,
        fmm_acc_uniform,
        fmm_acc_adaptive,
        bh_label,
        fmm_uniform_label,
        fmm_adaptive_label,
        xlabel="Accuracy parameter (theta or p)",
        ylabel="Simulation time [s]",
        title="Runtime vs Accuracy Parameter",
    )

    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Wrote comparison plot: {out_path}")

    if out_dir is not None:
        save_single_plot(
            out_dir / "compare_bodies.png",
            bh_bodies,
            fmm_bodies_uniform,
            fmm_bodies_adaptive,
            bh_label,
            fmm_uniform_label,
            fmm_adaptive_label,
            xlabel="Bodies",
            ylabel="Simulation time [s]",
            title="Runtime vs Bodies",
            xscale="log",
            yscale="log",
        )
        save_single_plot(
            out_dir / "compare_threads.png",
            bh_threads,
            fmm_threads_uniform,
            fmm_threads_adaptive,
            bh_label,
            fmm_uniform_label,
            fmm_adaptive_label,
            xlabel="OpenMP threads",
            ylabel="Simulation time [s]",
            title="Runtime vs Threads",
        )
        save_single_plot(
            out_dir / "compare_nodes.png",
            bh_nodes,
            fmm_nodes_uniform,
            fmm_nodes_adaptive,
            bh_label,
            fmm_uniform_label,
            fmm_adaptive_label,
            xlabel="MPI nodes",
            ylabel="Simulation time [s]",
            title="Runtime vs Nodes",
        )
        save_single_plot(
            out_dir / "compare_accuracy.png",
            bh_acc,
            fmm_acc_uniform,
            fmm_acc_adaptive,
            bh_label,
            fmm_uniform_label,
            fmm_adaptive_label,
            xlabel="Accuracy parameter (theta or p)",
            ylabel="Simulation time [s]",
            title="Runtime vs Accuracy Parameter",
        )
        print(f"Wrote separate comparison plots in: {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
