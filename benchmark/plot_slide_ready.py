#!/usr/bin/env python3
"""
Generate the four slide-ready performance panels (bodies, threads, nodes, accuracy)
from a benchmark run directory produced by benchmark.sh or benchmark_2nodes.sh.

The output is a single PNG containing the 2x2 grid used throughout the slides,
saved as <benchmark_dir>/plot_performance_panel.png.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Optional
import json

import numpy as np
import matplotlib

# Force the Agg backend so the script also works on headless nodes.
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402  (needs Agg selection above)


def load_numeric_table(path: Path) -> Optional[np.ndarray]:
    """Load a whitespace-delimited benchmark table, tolerating 'na' entries."""
    if not path.exists():
        print(f"Warning: {path.name} missing in {path.parent}, skipping.")
        return None
    try:
        data = np.genfromtxt(
            path,
            skip_header=1,
            invalid_raise=False,
            missing_values={"na", "NA", "NaN"},
            filling_values=np.nan,
        )
        if data.ndim == 1:
            data = data.reshape(1, -1)
        return data
    except Exception as exc:  # pragma: no cover - defensive logging
        print(f"Warning: could not parse {path}: {exc}")
        return None


def resolve_accuracy_table(benchmark_dir: Path, meta: dict) -> Optional[np.ndarray]:
    accuracy_label = str(meta.get("accuracy_label", "")).lower()
    method = str(meta.get("method", "")).lower()
    prefer_order = method == "fmm" or accuracy_label == "order"
    candidates = ["data_order.dat", "data_theta.dat"] if prefer_order else ["data_theta.dat", "data_order.dat"]
    for name in candidates:
        table = load_numeric_table(benchmark_dir / name)
        if table is not None:
            return table
    return None


def annotate_missing(ax: plt.Axes, message: str) -> None:
    """Visually indicate that a subplot has no data."""
    ax.text(
        0.5,
        0.5,
        message,
        ha="center",
        va="center",
        fontsize=12,
        fontweight="bold",
        transform=ax.transAxes,
    )
    ax.set_axis_off()


def plot_bodies(ax: plt.Axes, data: np.ndarray) -> None:
    bodies = data[:, 0]
    runtime = data[:, 3]

    ax.semilogx(bodies, runtime, "o-", linewidth=2.2, color="#1f77b4", label="Measured")

    ax.set_title("Runtime vs. Body Count", fontweight="bold")
    ax.set_xlabel("Bodies")
    ax.set_ylabel("Runtime [s]")
    ax.set_yscale("log")
    ax.set_xscale("log", base=10)
    min_runtime = runtime.min()
    max_runtime = runtime.max()
    ax.set_ylim(min_runtime * 0.8, max_runtime * 1.2)
    ax.grid(True, which="both", linestyle="--", alpha=0.35)
    ax.legend(loc="upper left", fontsize=9)


def plot_threads(ax: plt.Axes, data: np.ndarray) -> None:
    threads = data[:, 1]
    runtime = data[:, 2]

    ax.plot(
        threads,
        runtime,
        "o-",
        linewidth=2.2,
        color="#1f77b4",
        label="Runtime",
    )
    ax.set_title("Runtime vs. Threads", fontweight="bold")
    ax.set_xlabel("Threads")
    ax.set_ylabel("Runtime [s]")
    ax.set_xticks(threads)
    min_time = runtime.min()
    max_time = runtime.max()
    margin = max(0.05, (max_time - min_time) * 0.15)
    ax.set_ylim(min_time - margin, max_time + margin)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(loc="upper right", fontsize=8)

    explanation = (
        f"Observation: best runtime ({runtime.min():.2f}s) occurs at "
        f"{int(threads[np.argmin(runtime)])} threads.\n"
        "Adding more threads per rank hurts performance because each MPI rank\n"
        "already saturates memory bandwidth on the socket."
    )
    ax.text(
        0.02,
        0.95,
        explanation,
        transform=ax.transAxes,
        fontsize=8,
        verticalalignment="top",
        bbox=dict(boxstyle="round", facecolor="lavender", alpha=0.7),
    )


def plot_nodes(ax: plt.Axes, data: np.ndarray) -> None:
    nodes = data[:, 1]
    runtime = data[:, 2]

    ax.plot(
        nodes,
        runtime,
        "o-",
        linewidth=2.2,
        color="#d62728",
        label="Runtime",
    )
    ax.set_title("Runtime vs. Nodes", fontweight="bold")
    ax.set_xlabel("Nodes")
    ax.set_ylabel("Runtime [s]")
    ax.set_xticks(nodes)
    min_time = runtime.min()
    max_time = runtime.max()
    margin = max(0.1, (max_time - min_time) * 0.15)
    ax.set_ylim(min_time - margin, max_time + margin)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(loc="upper right", fontsize=8)

    speedup = runtime[0] / runtime[-1]
    ideal = nodes[-1] / nodes[0]
    efficiency = speedup / ideal * 100.0
    explanation = (
        f"Observation: scaling {int(nodes[0])}→{int(nodes[-1])} nodes gives "
        f"{speedup:.2f}× speedup\nwith ≈{efficiency:.1f}% efficiency. "
        "Residual time is due to communication overhead."
    )
    ax.text(
        0.02,
        0.95,
        explanation,
        transform=ax.transAxes,
        fontsize=8,
        verticalalignment="top",
        bbox=dict(boxstyle="round", facecolor="mistyrose", alpha=0.7),
    )


def plot_theta(ax: plt.Axes, data: np.ndarray, accuracy_label: str) -> None:
    theta = data[:, 0]
    runtime = data[:, 1]
    distance = data[:, 2] if data.shape[1] >= 3 else None

    order = np.argsort(theta)
    theta = theta[order]
    runtime = runtime[order]
    if distance is not None:
        distance = distance[order]

    ax.plot(theta, runtime, "o-", linewidth=2.2, color="#1f77b4", label="Runtime")
    ax.set_xlabel(accuracy_label)
    ax.set_ylabel("Runtime [s]")
    ax.set_title(f"{accuracy_label} Trade-off", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.35)

    if distance is not None:
        ax2 = ax.twinx()
        ax2.plot(
            theta,
            distance,
            "^--",
            linewidth=1.8,
            color="#ff7f0e",
            label="Mean rel acc error",
        )
        ax2.set_ylabel("Mean Relative Acceleration Error")
        ax2.set_yscale("log")
        lines = ax.get_lines() + ax2.get_lines()
        labels = [line.get_label() for line in lines]
        ax.legend(lines, labels, loc="upper right", fontsize=7)
    else:
        ax.legend(loc="upper right", fontsize=7)

    is_theta = accuracy_label.lower().startswith("theta") or "θ" in accuracy_label
    if distance is not None:
        if is_theta:
            explanation = (
                f"Interpretation: θ={theta[0]:.2f} is most accurate but slowest.\n"
                f"Runtime drops {runtime[0]/runtime[-1]:.1f}× by θ={theta[-1]:.2f}, "
                "while mean relative acceleration error grows\n"
                f"from {distance[0]:.1e} to {distance[-1]:.1e}. Choose θ≈1.0 for balance."
            )
        else:
            explanation = (
                f"Interpretation: order={theta[-1]:.0f} is most accurate but slowest.\n"
                f"Runtime rises {runtime[-1]/runtime[0]:.1f}× from order={theta[0]:.0f}, "
                "while mean relative acceleration error shrinks\n"
                f"from {distance[0]:.1e} to {distance[-1]:.1e}. Choose p=3–4 for balance."
            )
    else:
        if is_theta:
            explanation = "Runtime decreases as θ increases because the Barnes–Hut tree is pruned more aggressively."
        else:
            explanation = "Runtime increases with order because more expansion terms are evaluated."

    ax.text(
        0.02,
        0.93,
        explanation,
        transform=ax.transAxes,
        fontsize=8,
        verticalalignment="top",
        bbox=dict(boxstyle="round", facecolor="honeydew", alpha=0.7),
    )


def main() -> int:
    if len(sys.argv) != 2:
        print("Usage: python3 plot_slide_ready.py <benchmark_directory>")
        return 1

    benchmark_dir = Path(sys.argv[1]).expanduser().resolve()
    if not benchmark_dir.is_dir():
        print(f"Error: {benchmark_dir} is not a directory.")
        return 1

    data_bodies = load_numeric_table(benchmark_dir / "data_bodies.dat")
    data_threads = load_numeric_table(benchmark_dir / "data_threads.dat")
    data_nodes = load_numeric_table(benchmark_dir / "data_nodes.dat")
    accuracy_label = "θ"
    meta_path = benchmark_dir / "benchmark_meta.json"
    meta = {}
    if meta_path.exists():
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            accuracy_label = str(meta.get("accuracy_label", accuracy_label))
        except Exception:
            pass
    data_theta = resolve_accuracy_table(benchmark_dir, meta)

    fig, axes = plt.subplots(2, 2, figsize=(15, 10))

    if data_bodies is not None:
        plot_bodies(axes[0, 0], data_bodies)
    else:
        annotate_missing(axes[0, 0], "No bodies data")

    if data_threads is not None:
        plot_threads(axes[0, 1], data_threads)
    else:
        annotate_missing(axes[0, 1], "No threads data")

    if data_nodes is not None:
        plot_nodes(axes[1, 0], data_nodes)
    else:
        annotate_missing(axes[1, 0], "No nodes data")

    if data_theta is not None:
        plot_theta(axes[1, 1], data_theta, accuracy_label)
    else:
        annotate_missing(axes[1, 1], "No accuracy data")

    fig.suptitle(
        f"Benchmark Summary: {benchmark_dir.name}",
        fontsize=16,
        fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0.03, 1, 0.97])

    output_path = benchmark_dir / "plot_performance_panel.png"
    fig.savefig(output_path, dpi=300)
    print(f"Wrote slide-style performance panel to {output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
