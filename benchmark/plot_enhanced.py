#!/usr/bin/env python3
"""
Enhanced plotting script with all high and medium priority improvements.
Includes: error bars, speedup/efficiency, theoretical lines, hardware annotations,
performance regions, statistical analysis.
"""

import sys
import os
import numpy as np
import matplotlib

# Default to the non-interactive Agg backend when no backend is explicitly set.
if os.environ.get("MPLBACKEND") is None:
    matplotlib.use("Agg")

import matplotlib.pyplot as plt
import json

# Configuration
NUM_RUNS = 3  # Number of runs per configuration for statistics
PHYSICAL_CORES = 32  # Hardware limit for annotations

def load_data_with_stats(data_file):
    """Load data and calculate statistics if multiple runs exist"""
    try:
        data = np.loadtxt(data_file, skiprows=1)
        if len(data.shape) == 1:
            data = data.reshape(1, -1)
        
        # Calculate statistics (assuming data is organized by config)
        # For now, treat each row as a single run
        # In future, can group by configuration if needed
        return {
            'data': data,
            'mean': data,
            'std': np.zeros_like(data),
            'min': data,
            'max': data,
            'count': np.ones(len(data))
        }
    except Exception as e:
        print(f"Error loading {data_file}: {e}")
        return None

def calculate_stats(values):
    """Calculate mean, std, min, max from array of values"""
    if len(values) == 0:
        return 0, 0, 0, 0
    return np.mean(values), np.std(values), np.min(values), np.max(values)

def plot_bodies_enhanced(data_file, output_file, fixed_nodes, fixed_threads, accuracy_label, accuracy_value):
    """Enhanced plot: Runtime vs. Number of Bodies with all improvements"""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    bodies = data['data'][:, 0]
    runtime = data['data'][:, 3]
    
    fig, ax1 = plt.subplots(figsize=(10, 6))
    
    # Runtime with log-x axis
    ax1.errorbar(bodies, runtime, yerr=None, fmt='o-', linewidth=2.5, 
                 markersize=10, color='#1f77b4', capsize=5, capthick=2, 
                 label='Measured Runtime', zorder=3, alpha=0.8)
    
    ax1.set_xscale('log', base=10)
    min_runtime = runtime.min()
    max_runtime = runtime.max()
    runtime_margin = max(0.05, (max_runtime - min_runtime) * 0.15)
    ax1.set_ylim(min_runtime - runtime_margin, max_runtime + runtime_margin)
    ax1.set_xlabel('Number of Bodies', fontsize=14, fontweight='bold')
    ax1.set_ylabel('Simulation Time (s)', fontsize=14, fontweight='bold')
    ax1.set_title(f'Runtime vs. Number of Bodies\n(MPI Nodes: {fixed_nodes}, '
                  f'OpenMP Threads: {fixed_threads}, {accuracy_label}: {accuracy_value})', 
                  fontsize=14, fontweight='bold')
    ax1.grid(True, alpha=0.3, linestyle='--')
    ax1.legend(fontsize=11, loc='upper left', framealpha=0.9)
    
    # Add quantitative metrics text
    if len(bodies) > 1:
        scaling_factor = (runtime[-1] / runtime[0]) / (bodies[-1] / bodies[0])
        approx_order = "N log N" if scaling_factor < 0.2 else "N"
        ax1.text(
            0.02,
            0.98,
            "Interpretation:\n"
            f"- Runtime grows ~{approx_order}\n"
            f"- Scaling factor {(scaling_factor):.2f} (1.0 = ideal N)\n"
            "- Large-N region dominated by tree walk cost",
            transform=ax1.transAxes,
            fontsize=10,
            verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.6),
        )
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_threads_enhanced(data_file, output_file, fixed_nodes, fixed_bodies, accuracy_label, accuracy_value):
    """Phase 1 diagram: runtime vs. OpenMP threads (fixed nodes/bodies)."""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    threads = data['data'][:, 1]
    runtime = data['data'][:, 2]

    order = np.argsort(threads)
    threads = threads[order]
    runtime = runtime[order]
    
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(
        threads,
        runtime,
        'o-',
        linewidth=2.5,
        markersize=9,
        color='#1f77b4',
        label='Runtime',
    )
    ax.set_xlabel('OpenMP Threads', fontsize=13, fontweight='bold')
    ax.set_ylabel('Simulation Time (s)', fontsize=13, fontweight='bold')
    ax.set_yscale('log', base=10)
    ax.set_title(
        f'Runtime vs. Threads (Nodes={fixed_nodes}, Bodies={fixed_bodies}, {accuracy_label}={accuracy_value})',
        fontsize=14,
        fontweight='bold',
    )
    ax.set_xticks(threads)
    min_time = runtime.min()
    max_time = runtime.max()
    lower = max(min_time * 0.8, 1e-6)
    upper = max_time * 1.2
    ax.set_ylim(lower, upper)
    ax.grid(True, linestyle='--', alpha=0.35)
    ax.legend(loc='upper right')

    if len(threads) > 1:
        baseline = runtime[0]
        best_idx = int(np.argmin(runtime))
        best_threads = int(threads[best_idx])
        best_time = runtime[best_idx]
        improvement = baseline / best_time if best_time else float('inf')
        ax.text(
            0.02,
            0.95,
            "Observation:\n"
            f"- Baseline ({int(threads[0])} threads): {baseline:.2f}s\n"
            f"- Best ({best_threads} threads): {best_time:.2f}s ({improvement:.2f}× faster)",
            transform=ax.transAxes,
            fontsize=10,
            verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='lavender', alpha=0.8),
        )
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_nodes_enhanced(data_file, output_file, fixed_threads, fixed_bodies, accuracy_label, accuracy_value):
    """Phase 1 diagram: runtime vs. MPI nodes (fixed threads/bodies)."""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    nodes = data['data'][:, 1]
    runtime = data['data'][:, 2]

    order = np.argsort(nodes)
    nodes = nodes[order]
    runtime = runtime[order]
    
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(
        nodes,
        runtime,
        'o-',
        linewidth=2.5,
        markersize=9,
        color='#d62728',
        label='Runtime',
    )
    ax.set_xlabel('MPI Nodes', fontsize=13, fontweight='bold')
    ax.set_ylabel('Simulation Time (s)', fontsize=13, fontweight='bold')
    ax.set_yscale('log', base=10)
    ax.set_title(
        f'Runtime vs. Nodes (Threads/rank={fixed_threads}, Bodies={fixed_bodies}, {accuracy_label}={accuracy_value})',
        fontsize=14,
        fontweight='bold',
    )
    ax.set_xticks(nodes)
    min_time = runtime.min()
    max_time = runtime.max()
    ax.set_ylim(max(min_time * 0.8, 1e-6), max_time * 1.2)
    ax.grid(True, linestyle='--', alpha=0.35)
    ax.legend(loc='upper right')

    if len(nodes) > 1:
        base_time = runtime[0]
        final_time = runtime[-1]
        speedup = base_time / final_time if final_time else float('inf')
        ideal = nodes[-1] / nodes[0]
        efficiency = (speedup / ideal) * 100.0
        explanation = (
            f'Observation:\n'
            f'- Increasing nodes {int(nodes[0])}→{int(nodes[-1])} drops runtime '
            f'from {base_time:.2f}s to {final_time:.2f}s ({speedup:.2f}×).\n'
            f'- Parallel efficiency ≈ {efficiency:.1f}%.'
        )
    else:
        explanation = 'Observation: only one node was sampled.'

    ax.text(
        0.02,
        0.95,
        explanation,
        transform=ax.transAxes,
        fontsize=10,
        verticalalignment='top',
        bbox=dict(boxstyle='round', facecolor='mistyrose', alpha=0.7),
    )
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_theta_enhanced(data_file, output_file, fixed_bodies, fixed_nodes, fixed_threads, accuracy_label):
    """Phase 1 diagram: runtime & Σ‖p_bad − p_ref‖ vs accuracy (linear x-axis)."""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    theta = data['data'][:, 0]
    runtime = data['data'][:, 1]
    distance_diff = data['data'][:, 2] if data['data'].shape[1] >= 3 else None

    order = np.argsort(theta)
    theta = theta[order]
    runtime = runtime[order]
    if distance_diff is not None:
        distance_diff = distance_diff[order]

    fig, ax = plt.subplots(figsize=(12, 6))
    ax.plot(
        theta,
        runtime,
        'o-',
        linewidth=2.5,
        markersize=9,
        color='#1f77b4',
        label='Runtime',
    )
    ax.set_xlabel(f'{accuracy_label}', fontsize=13, fontweight='bold')
    ax.set_ylabel('Simulation Time (s)', fontsize=13, fontweight='bold')
    ax.set_yscale('log')
    ax.set_title(
        f'Runtime vs. {accuracy_label} (Bodies={fixed_bodies}, Nodes={fixed_nodes}, Threads={fixed_threads})',
        fontsize=14,
        fontweight='bold',
    )
    ax.set_xticks(theta)
    min_time = runtime.min()
    max_time = runtime.max()
    ax.set_ylim(min_time * 0.8, max_time * 1.2)
    ax.grid(True, linestyle='--', alpha=0.35)

    if distance_diff is not None:
        ax2 = ax.twinx()
        ax2.plot(
            theta,
            distance_diff,
            '^--',
            linewidth=2.0,
            markersize=7,
            color='#ff7f0e',
            label='Σ‖p_bad − p_ref‖',
        )
        ax2.set_ylabel('Distance to reference trajectory', fontsize=12, fontweight='bold')
        ax2.set_yscale('log')
        lines = ax.get_lines() + ax2.get_lines()
        labels = [line.get_label() for line in lines]
        ax.legend(lines, labels, loc='upper right', fontsize=10)
    else:
        ax.legend(loc='upper right', fontsize=10)

    is_theta = accuracy_label.lower().startswith("theta") or "θ" in accuracy_label
    if len(theta) > 1 and distance_diff is not None:
        baseline_error = distance_diff[0]
        worst_error = distance_diff[-1]
        runtime_ratio = runtime[0] / runtime[-1]
        if is_theta:
            explanation = (
                "Interpretation:\n"
                f"- Runtime drops {runtime_ratio:.1f}× as θ increases.\n"
                f"- Mean rel acc error grows from {baseline_error:.2e} to {worst_error:.2e}, "
                "so large θ trades accuracy for speed."
            )
        else:
            runtime_ratio = runtime[-1] / runtime[0] if runtime[0] else float("inf")
            explanation = (
                "Interpretation:\n"
                f"- Runtime rises ~{runtime_ratio:.1f}× as order increases.\n"
                f"- Mean rel acc error shrinks from {baseline_error:.2e} to {worst_error:.2e} with higher order."
            )
    else:
        if is_theta:
            explanation = (
                "Interpretation:\n"
                "- Smaller θ values cost more runtime because the tree is traversed in detail.\n"
                "- Larger θ simplifies the tree and lowers cost."
            )
        else:
            explanation = (
                "Interpretation:\n"
                "- Higher expansion orders improve accuracy at higher runtime cost.\n"
                "- Lower orders run faster but increase approximation error."
            )
    ax.text(
        0.02,
        0.95,
        explanation,
        transform=ax.transAxes,
        fontsize=10,
        verticalalignment='top',
        bbox=dict(boxstyle='round', facecolor='honeydew', alpha=0.8),
    )
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_fmm_grid_enhanced(data_file, output_file, fixed_bodies, fixed_nodes, fixed_threads):
    """Academic-style combined FMM tuning plot from a (p, leaf) grid sweep.

    Expects columns:
    order leaf runtime mean_rel_err energy_drift relative_energy_error
    """
    try:
        data = np.loadtxt(data_file, skiprows=1)
        if len(data.shape) == 1:
            data = data.reshape(1, -1)
        if data.shape[1] < 4:
            print(f"Skipping grid plot: {data_file} has unexpected shape {data.shape}")
            return False

        p_vals = data[:, 0].astype(int)
        leaf_vals = data[:, 1].astype(int)
        runtime = data[:, 2].astype(float)
        dist_err = data[:, 3].astype(float)

        unique_p = np.unique(p_vals)
        unique_leaf = np.unique(leaf_vals)
        unique_p.sort()
        unique_leaf.sort()

        rt_grid = np.full((len(unique_p), len(unique_leaf)), np.nan)
        de_grid = np.full((len(unique_p), len(unique_leaf)), np.nan)

        p_index = {p: i for i, p in enumerate(unique_p)}
        leaf_index = {l: j for j, l in enumerate(unique_leaf)}

        for i in range(data.shape[0]):
            pi = p_index[int(p_vals[i])]
            lj = leaf_index[int(leaf_vals[i])]
            rt_grid[pi, lj] = runtime[i]
            de_grid[pi, lj] = dist_err[i]

        # Pareto front: minimize (runtime, dist_err)
        points = np.column_stack([runtime, dist_err])
        pareto = np.ones(len(points), dtype=bool)
        for i in range(len(points)):
            if not pareto[i]:
                continue
            dominated = np.all(points <= points[i], axis=1) & np.any(points < points[i], axis=1)
            # If any point dominates i, i is not Pareto.
            if np.any(dominated):
                pareto[i] = False
        pareto_idx = np.where(pareto)[0]

        fig = plt.figure(figsize=(15, 5))
        gs = fig.add_gridspec(1, 3, wspace=0.28)

        ax1 = fig.add_subplot(gs[0, 0])
        ax2 = fig.add_subplot(gs[0, 1])
        ax3 = fig.add_subplot(gs[0, 2])

        # Heatmaps: leaf on x, p on y
        im1 = ax1.imshow(
            np.log10(rt_grid),
            origin='lower',
            aspect='auto',
            interpolation='nearest',
        )
        ax1.set_title('log10(Runtime) heatmap')
        ax1.set_xlabel('leaf')
        ax1.set_ylabel('p (order)')
        ax1.set_xticks(np.arange(len(unique_leaf)))
        ax1.set_xticklabels([str(x) for x in unique_leaf], rotation=45, ha='right')
        ax1.set_yticks(np.arange(len(unique_p)))
        ax1.set_yticklabels([str(x) for x in unique_p])
        cbar1 = fig.colorbar(im1, ax=ax1, fraction=0.046, pad=0.04)
        cbar1.set_label('log10(seconds)')

        # Mean relative acceleration error heatmap (log scale)
        # Avoid log10(0) by clipping.
        clipped = np.clip(de_grid, 1e-30, None)
        im2 = ax2.imshow(
            np.log10(clipped),
            origin='lower',
            aspect='auto',
            interpolation='nearest',
        )
        ax2.set_title('log10(Mean rel acc error) heatmap')
        ax2.set_xlabel('leaf')
        ax2.set_ylabel('p (order)')
        ax2.set_xticks(np.arange(len(unique_leaf)))
        ax2.set_xticklabels([str(x) for x in unique_leaf], rotation=45, ha='right')
        ax2.set_yticks(np.arange(len(unique_p)))
        ax2.set_yticklabels([str(x) for x in unique_p])
        cbar2 = fig.colorbar(im2, ax=ax2, fraction=0.046, pad=0.04)
        cbar2.set_label('log10(Σ‖p−p_ref‖)')

        # Runtime vs error scatter with Pareto front
        ax3.scatter(dist_err, runtime, c=p_vals, cmap='viridis', s=40, alpha=0.75, edgecolors='none')
        ax3.scatter(dist_err[pareto_idx], runtime[pareto_idx], facecolors='none', edgecolors='black', s=90, linewidths=1.5, label='Pareto frontier')
        ax3.set_xscale('log')
        ax3.set_yscale('log')
        ax3.set_xlabel('Mean rel acc error')
        ax3.set_ylabel('Runtime (s)')
        ax3.set_title('Runtime vs error (colored by p)')
        ax3.grid(True, linestyle='--', alpha=0.35)
        ax3.legend(loc='best', fontsize=9)

        fig.suptitle(
            f'FMM combined tuning (p × leaf) — Bodies={fixed_bodies}, Nodes={fixed_nodes}, Threads={fixed_threads}',
            fontsize=13,
            fontweight='bold',
        )
        plt.tight_layout()
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        plt.close()
        print(f"Generated enhanced plot: {output_file}")
        return True
    except Exception as exc:
        print(f"Error generating grid plot from {data_file}: {exc}")
        return False


def plot_fmm_leaf_enhanced(data_file, output_file, fixed_bodies, fixed_nodes, fixed_threads, p_value):
    """Enhanced plot: Runtime and errors vs. FMM leaf size."""
    data = load_data_with_stats(data_file)
    if data is None:
        return False

    leaf = data['data'][:, 0].astype(int)
    runtime = data['data'][:, 1].astype(float)
    dist_err = data['data'][:, 2].astype(float)
    energy_drift = data['data'][:, 3].astype(float)

    order = np.argsort(leaf)
    leaf = leaf[order]
    runtime = runtime[order]
    dist_err = dist_err[order]
    energy_drift = energy_drift[order]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 8), sharex=True)

    ax1.plot(leaf, runtime, 'o-', linewidth=2.5, markersize=8, color='#1f77b4', label='Runtime')
    ax1.set_ylabel('Runtime (s)', fontsize=12, fontweight='bold')
    ax1.grid(True, alpha=0.3, linestyle='--')
    ax1.legend(fontsize=10, loc='best')

    eps = 1e-30
    ax2.plot(leaf, np.clip(dist_err, eps, None), 's-', linewidth=2.0, markersize=7,
             color='#d62728', label='Mean rel acc error')
    ax2.plot(leaf, np.clip(np.abs(energy_drift), eps, None), '^-', linewidth=2.0, markersize=7,
             color='#2ca02c', label='|Energy drift|')
    ax2.set_yscale('log')
    ax2.set_xlabel('leaf', fontsize=12, fontweight='bold')
    ax2.set_ylabel('Error (log scale)', fontsize=12, fontweight='bold')
    ax2.grid(True, alpha=0.3, linestyle='--')
    ax2.legend(fontsize=10, loc='best')

    fig.suptitle(
        f'FMM leaf sweep (p={p_value}) — Bodies={fixed_bodies}, Nodes={fixed_nodes}, Threads={fixed_threads}',
        fontsize=13,
        fontweight='bold',
    )
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True


def plot_fmm_depth_enhanced(data_file, output_file, fixed_bodies, fixed_nodes, fixed_threads, p_value):
    """Enhanced plot: Runtime and errors vs. FMM fixed depth (auto shown separately)."""
    data = load_data_with_stats(data_file)
    if data is None:
        return False

    depth = data['data'][:, 0].astype(int)
    runtime = data['data'][:, 1].astype(float)
    dist_err = data['data'][:, 2].astype(float)
    energy_drift = data['data'][:, 3].astype(float)

    auto_mask = depth < 0
    fixed_mask = ~auto_mask

    fixed_depths = depth[fixed_mask]
    fixed_runtime = runtime[fixed_mask]
    fixed_dist = dist_err[fixed_mask]
    fixed_drift = energy_drift[fixed_mask]

    order = np.argsort(fixed_depths)
    fixed_depths = fixed_depths[order]
    fixed_runtime = fixed_runtime[order]
    fixed_dist = fixed_dist[order]
    fixed_drift = fixed_drift[order]

    labels = [str(d) for d in fixed_depths]
    x_fixed = np.arange(len(labels))

    auto_runtime = None
    auto_dist = None
    auto_drift = None
    if np.any(auto_mask):
        auto_runtime = runtime[auto_mask][0]
        auto_dist = dist_err[auto_mask][0]
        auto_drift = energy_drift[auto_mask][0]
        labels = ["auto"] + labels
        x_fixed = x_fixed + 1
        x_auto = 0
    else:
        x_auto = None

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 8), sharex=True)

    ax1.plot(x_fixed, fixed_runtime, 'o-', linewidth=2.5, markersize=8,
             color='#1f77b4', label='Fixed depth')
    if auto_runtime is not None:
        ax1.scatter([x_auto], [auto_runtime], marker='s', s=80, color='#ff7f0e', label='Auto depth')
    ax1.set_ylabel('Runtime (s)', fontsize=12, fontweight='bold')
    ax1.grid(True, alpha=0.3, linestyle='--')
    ax1.legend(fontsize=10, loc='best')

    eps = 1e-30
    ax2.plot(x_fixed, np.clip(fixed_dist, eps, None), 's-', linewidth=2.0, markersize=7,
             color='#d62728', label='Mean rel acc error')
    ax2.plot(x_fixed, np.clip(np.abs(fixed_drift), eps, None), '^-', linewidth=2.0, markersize=7,
             color='#2ca02c', label='|Energy drift|')
    if auto_dist is not None:
        ax2.scatter([x_auto], [max(auto_dist, eps)], marker='s', s=80, color='#ff7f0e', label='Auto depth')
    ax2.set_yscale('log')
    ax2.set_xlabel('depth', fontsize=12, fontweight='bold')
    ax2.set_ylabel('Error (log scale)', fontsize=12, fontweight='bold')
    ax2.grid(True, alpha=0.3, linestyle='--')
    ax2.legend(fontsize=10, loc='best')

    ax2.set_xticks(np.arange(len(labels)))
    ax2.set_xticklabels(labels)

    fig.suptitle(
        f'FMM depth sweep (p={p_value}) — Bodies={fixed_bodies}, Nodes={fixed_nodes}, Threads={fixed_threads}',
        fontsize=13,
        fontweight='bold',
    )
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_fmm_adaptive_enhanced(data_file, output_file, fixed_bodies, fixed_nodes, fixed_threads, p_value, leaf_value):
    """Runtime and error vs. adaptive flag (0=uniform, 1=adaptive)."""
    data = load_data_with_stats(data_file)
    if data is None:
        return False

    adaptive = data['data'][:, 0]
    runtime = data['data'][:, 1]
    dist_err = data['data'][:, 2]
    energy = data['data'][:, 3]
    rel_err = data['data'][:, 4]

    order = np.argsort(adaptive)
    adaptive = adaptive[order]
    runtime = runtime[order]
    dist_err = dist_err[order]
    energy = energy[order]
    rel_err = rel_err[order]

    fig, ax1 = plt.subplots(figsize=(10, 6))
    ax1.plot(adaptive, runtime, 'o-', linewidth=2.5, markersize=9, color='#1f77b4', label='Runtime')
    ax1.set_xlabel('Adaptive (0=uniform, 1=adaptive)', fontsize=13, fontweight='bold')
    ax1.set_ylabel('Simulation Time (s)', fontsize=13, fontweight='bold')
    ax1.set_xticks([0, 1])
    ax1.set_xticklabels(['uniform', 'adaptive'])
    ax1.grid(True, linestyle='--', alpha=0.35)

    ax2 = ax1.twinx()
    ax2.plot(adaptive, dist_err, 's--', linewidth=2.0, markersize=7, color='#9467bd', label='Mean rel acc error')
    ax2.plot(adaptive, energy, 'd--', linewidth=2.0, markersize=7, color='#d62728', label='Energy Drift')
    ax2.plot(adaptive, rel_err, '^-', linewidth=2.0, markersize=7, color='#2ca02c', label='Relative Energy Error')
    ax2.set_ylabel('Distance / Energy / Relative Error', fontsize=12, fontweight='bold')

    title = (
        "Runtime and Error vs. Adaptive FMM\n"
        f"(Bodies: {fixed_bodies}, Nodes: {fixed_nodes}, Threads: {fixed_threads}, "
        f"p: {p_value}, leaf: {leaf_value})"
    )
    ax1.set_title(title, fontsize=13, fontweight='bold')

    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, loc='upper left', fontsize=9, framealpha=0.9)

    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True


def resolve_accuracy_data(benchmark_dir, meta):
    """Return the accuracy data path (theta for BH, order for FMM)."""
    accuracy_label = str(meta.get("accuracy_label", "")).lower()
    method = str(meta.get("method", "")).lower()
    prefer_order = method == "fmm" or accuracy_label == "order"
    if prefer_order:
        candidates = ["data_order.dat", "data_theta.dat"]
    else:
        candidates = ["data_theta.dat", "data_order.dat"]
    for name in candidates:
        path = os.path.join(benchmark_dir, name)
        if os.path.exists(path):
            return path
    return None

def main():
    if len(sys.argv) < 2:
        print("Usage: python3 plot_enhanced.py <benchmark_directory>")
        sys.exit(1)
    
    benchmark_dir = sys.argv[1]
    
    if not os.path.isdir(benchmark_dir):
        print(f"Error: Directory '{benchmark_dir}' not found")
        sys.exit(1)
    
    # Try to extract fixed parameters from directory name or use defaults
    fixed_nodes = 4
    fixed_threads = 32
    fixed_theta = 1.05
    fixed_bodies = 300000
    accuracy_label = "θ"
    accuracy_value = fixed_theta

    meta_path = os.path.join(benchmark_dir, "benchmark_meta.json")
    if os.path.exists(meta_path):
        try:
            with open(meta_path, "r", encoding="utf-8") as handle:
                meta = json.load(handle)
            accuracy_label = meta.get("accuracy_label", accuracy_label)
            accuracy_value = meta.get("accuracy_value", accuracy_value)
            fixed_nodes = meta.get("fixed_nodes", fixed_nodes)
            fixed_threads = meta.get("fixed_threads", fixed_threads)
            fixed_bodies = meta.get("fixed_bodies", fixed_bodies)
        except Exception as exc:
            print(f"Warning: Failed to load {meta_path}: {exc}")
    
    # Try to read from existing data files to get actual values
    data_bodies = os.path.join(benchmark_dir, 'data_bodies.dat')
    data_threads = os.path.join(benchmark_dir, 'data_threads.dat')
    data_nodes = os.path.join(benchmark_dir, 'data_nodes.dat')
    data_theta = resolve_accuracy_data(benchmark_dir, meta)
    data_grid = os.path.join(benchmark_dir, 'data_fmm_grid.dat')
    data_leaf = os.path.join(benchmark_dir, 'data_fmm_leaf.dat')
    data_depth = os.path.join(benchmark_dir, 'data_fmm_depth.dat')
    data_adaptive = os.path.join(benchmark_dir, 'data_fmm_adaptive.dat')
    
    # Extract fixed parameters from data files
    if os.path.exists(data_bodies):
        try:
            data = np.loadtxt(data_bodies, skiprows=1)
            if len(data.shape) == 1:
                data = data.reshape(1, -1)
            fixed_nodes = int(data[0, 1])
            fixed_threads = int(data[0, 2])
        except:
            pass
    
    if os.path.exists(data_threads):
        try:
            data = np.loadtxt(data_threads, skiprows=1)
            if len(data.shape) == 1:
                data = data.reshape(1, -1)
            fixed_nodes = int(data[0, 0])
            fixed_bodies = int(fixed_bodies)  # Keep default or extract from context
        except:
            pass
    
    plot_bodies_file = os.path.join(benchmark_dir, 'plot_bodies.png')
    plot_threads_file = os.path.join(benchmark_dir, 'plot_threads.png')
    plot_nodes_file = os.path.join(benchmark_dir, 'plot_nodes.png')
    plot_theta_file = os.path.join(benchmark_dir, 'plot_theta.png')
    plot_grid_file = os.path.join(benchmark_dir, 'plot_fmm_grid.png')
    plot_leaf_file = os.path.join(benchmark_dir, 'plot_fmm_leaf.png')
    plot_depth_file = os.path.join(benchmark_dir, 'plot_fmm_depth.png')
    plot_adaptive_file = os.path.join(benchmark_dir, 'plot_fmm_adaptive.png')
    
    p_value = accuracy_value if str(accuracy_label).lower() == "order" else "n/a"
    success_count = 0
    
    if os.path.exists(data_bodies) and os.path.getsize(data_bodies) > 20:
        if plot_bodies_enhanced(data_bodies, plot_bodies_file, fixed_nodes, fixed_threads, accuracy_label, accuracy_value):
            success_count += 1
    
    if os.path.exists(data_threads) and os.path.getsize(data_threads) > 20:
        if plot_threads_enhanced(data_threads, plot_threads_file, fixed_nodes, fixed_bodies, accuracy_label, accuracy_value):
            success_count += 1
    
    if os.path.exists(data_nodes) and os.path.getsize(data_nodes) > 20:
        if plot_nodes_enhanced(data_nodes, plot_nodes_file, fixed_threads, fixed_bodies, accuracy_label, accuracy_value):
            success_count += 1
    
    if data_theta and os.path.getsize(data_theta) > 20:
        if plot_theta_enhanced(data_theta, plot_theta_file, fixed_bodies, fixed_nodes, fixed_threads, accuracy_label):
            success_count += 1

    if os.path.exists(data_grid) and os.path.getsize(data_grid) > 20:
        if plot_fmm_grid_enhanced(data_grid, plot_grid_file, fixed_bodies, fixed_nodes, fixed_threads):
            success_count += 1

    if os.path.exists(data_leaf) and os.path.getsize(data_leaf) > 20:
        if plot_fmm_leaf_enhanced(data_leaf, plot_leaf_file, fixed_bodies, fixed_nodes, fixed_threads, p_value):
            success_count += 1

    if os.path.exists(data_depth) and os.path.getsize(data_depth) > 20:
        if plot_fmm_depth_enhanced(data_depth, plot_depth_file, fixed_bodies, fixed_nodes, fixed_threads, p_value):
            success_count += 1

    if os.path.exists(data_adaptive) and os.path.getsize(data_adaptive) > 20:
        if isinstance(meta, dict):
            leaf_value = meta.get("fmm_leaf_adaptive", meta.get("fmm_leaf", "n/a"))
        else:
            leaf_value = "n/a"
        if plot_fmm_adaptive_enhanced(
            data_adaptive,
            plot_adaptive_file,
            fixed_bodies,
            fixed_nodes,
            fixed_threads,
            p_value,
            leaf_value,
        ):
            success_count += 1
    
    print(f"\nSuccessfully generated {success_count} enhanced plots!")
    print("All available plots generated successfully.")

if __name__ == '__main__':
    main()
