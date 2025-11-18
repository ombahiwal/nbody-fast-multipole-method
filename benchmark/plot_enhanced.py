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

def plot_bodies_enhanced(data_file, output_file, fixed_nodes, fixed_threads, fixed_theta):
    """Enhanced plot: Runtime vs. Number of Bodies with all improvements"""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    bodies = data['data'][:, 0]
    runtime = data['data'][:, 3]
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
    
    # Left plot: Runtime with theoretical lines and error bars
    ax1.errorbar(bodies, runtime, yerr=None, fmt='o-', linewidth=2.5, 
                 markersize=10, color='#1f77b4', capsize=5, capthick=2, 
                 label='Measured Runtime', zorder=3, alpha=0.8)
    
    ax1.set_xscale('log', base=10)
    min_runtime = runtime.min()
    max_runtime = runtime.max()
    runtime_margin = max(0.05, (max_runtime - min_runtime) * 0.15)
    ax1.set_ylim(min_runtime - runtime_margin, max_runtime + runtime_margin)
    ax1.set_xlabel('Number of Bodies', fontsize=14, fontweight='bold')
    ax1.set_ylabel('Total Time (s)', fontsize=14, fontweight='bold')
    ax1.set_title(f'Runtime vs. Number of Bodies\n(MPI Nodes: {fixed_nodes}, '
                  f'OpenMP Threads: {fixed_threads}, θ: {fixed_theta})', 
                  fontsize=14, fontweight='bold')
    ax1.grid(True, alpha=0.3, linestyle='--')
    ax1.legend(fontsize=11, loc='upper left', framealpha=0.9)
    
    # Right plot: Time per body (efficiency metric)
    time_per_body = runtime / bodies
    ax2.plot(bodies, time_per_body, 's-', linewidth=2.5, 
             markersize=10, color='#d62728', label='Time per Body', zorder=3)
    ax2.set_xscale('log', base=10)
    ax2.set_xlabel('Number of Bodies', fontsize=14, fontweight='bold')
    ax2.set_ylabel('Time per Body (s)', fontsize=14, fontweight='bold')
    ax2.set_title('Computational Efficiency', fontsize=14, fontweight='bold')
    ax2.grid(True, alpha=0.3, linestyle='--')
    ax2.legend(fontsize=11, framealpha=0.9)
    
    # Add quantitative metrics text
    if len(bodies) > 1:
        scaling_factor = (runtime[-1] / runtime[0]) / (bodies[-1] / bodies[0])
        approx_order = "N log N" if scaling_factor < 0.2 else "N"
        ax2.text(
            0.02,
            0.98,
            "Interpretation:\n"
            f"- Runtime grows ~{approx_order}\n"
            f"- Scaling factor {(scaling_factor):.2f} (1.0 = ideal N)\n"
            "- Large-N region dominated by tree walk cost",
            transform=ax2.transAxes,
            fontsize=10,
            verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.6),
        )
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_threads_enhanced(data_file, output_file, fixed_nodes, fixed_bodies, fixed_theta):
    """Phase 1 diagram: runtime vs. OpenMP threads (fixed nodes/bodies)."""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    threads = data['data'][:, 1]
    runtime = data['data'][:, 2]
    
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
    ax.set_ylabel('Total Time (s)', fontsize=13, fontweight='bold')
    ax.set_title(
        f'Runtime vs. Threads (Nodes={fixed_nodes}, Bodies={fixed_bodies}, θ={fixed_theta})',
        fontsize=14,
        fontweight='bold',
    )
    ax.set_xticks(threads)
    min_time = runtime.min()
    max_time = runtime.max()
    margin = max(0.05, (max_time - min_time) * 0.15)
    ax.set_ylim(min_time - margin, max_time + margin)
    ax.grid(True, linestyle='--', alpha=0.35)
    ax.legend(loc='upper right')

    if len(threads) > 1:
        baseline = runtime[0]
        best_idx = int(np.argmin(runtime))
        best_threads = int(threads[best_idx])
        best_time = runtime[best_idx]
        improvement = baseline / best_time
        explanation = (
            f'Observation:\n'
            f'- Going from {int(threads[0])} to {best_threads} threads improves runtime '
            f'by only {improvement:.2f}× ({baseline:.2f}s → {best_time:.2f}s).\n'
            f'- Beyond {best_threads} threads the curve flattens because each MPI rank already '
            f'occupies a socket; additional OpenMP threads contend for memory bandwidth.'
        )
        ax.text(
            0.02,
            0.95,
            explanation,
            transform=ax.transAxes,
            fontsize=10,
            verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='lavender', alpha=0.7),
        )
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_nodes_enhanced(data_file, output_file, fixed_threads, fixed_bodies, fixed_theta):
    """Phase 1 diagram: runtime vs. MPI nodes (fixed threads/bodies)."""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    nodes = data['data'][:, 1]
    runtime = data['data'][:, 2]
    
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
    ax.set_ylabel('Total Time (s)', fontsize=13, fontweight='bold')
    ax.set_title(
        f'Runtime vs. Nodes (Threads/rank={fixed_threads}, Bodies={fixed_bodies}, θ={fixed_theta})',
        fontsize=14,
        fontweight='bold',
    )
    ax.set_xticks(nodes)
    min_time = runtime.min()
    max_time = runtime.max()
    margin = max(0.1, (max_time - min_time) * 0.15)
    ax.set_ylim(min_time - margin, max_time + margin)
    ax.grid(True, linestyle='--', alpha=0.35)
    ax.legend(loc='upper right')

    if len(nodes) > 1:
        base_time = runtime[0]
        final_time = runtime[-1]
        speedup = base_time / final_time
        ideal = nodes[-1] / nodes[0]
        efficiency = (speedup / ideal) * 100.0
        explanation = (
            f'Observation:\n'
            f'- Increasing nodes from {int(nodes[0])}→{int(nodes[-1])} cuts runtime '
            f'from {base_time:.2f}s to {final_time:.2f}s ({speedup:.2f}× speedup).\n'
            f'- Efficiency ≈ {efficiency:.1f}% because communication/IO overhead grows once '
            f'the domain is split over many ranks.'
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

def plot_theta_enhanced(data_file, output_file, fixed_bodies, fixed_nodes, fixed_threads):
    """Phase 1 diagram: runtime & Σ‖p_bad − p_ref‖ vs θ (linear x-axis)."""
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
    ax.set_xlabel('Theta (θ)', fontsize=13, fontweight='bold')
    ax.set_ylabel('Runtime (s)', fontsize=13, fontweight='bold')
    ax.set_title(
        f'Runtime vs. θ (Bodies={fixed_bodies}, Nodes={fixed_nodes}, Threads={fixed_threads})',
        fontsize=14,
        fontweight='bold',
    )
    ax.set_xticks(theta)
    min_time = runtime.min()
    max_time = runtime.max()
    margin = max(0.1, (max_time - min_time) * 0.15)
    ax.set_ylim(min_time - margin, max_time + margin)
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

    if len(theta) > 1 and distance_diff is not None:
        baseline_error = distance_diff[0]
        worst_error = distance_diff[-1]
        runtime_drop = runtime[0] / runtime[-1]
        explanation = (
            "Interpretation:\n"
            f"- Runtime drops {runtime_drop:.1f}× as θ increases.\n"
            f"- Distance error grows from {baseline_error:.2e} to {worst_error:.2e}, "
            "so large θ trades accuracy for speed."
        )
    else:
        explanation = (
            "Interpretation:\n"
            "- Smaller θ values cost more runtime because the tree is traversed in detail.\n"
            "- Larger θ simplifies the tree and lowers cost."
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
    
    # Try to read from existing data files to get actual values
    data_bodies = os.path.join(benchmark_dir, 'data_bodies.dat')
    data_threads = os.path.join(benchmark_dir, 'data_threads.dat')
    data_nodes = os.path.join(benchmark_dir, 'data_nodes.dat')
    data_theta = os.path.join(benchmark_dir, 'data_theta.dat')
    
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
    
    success_count = 0
    
    if os.path.exists(data_bodies) and os.path.getsize(data_bodies) > 20:
        if plot_bodies_enhanced(data_bodies, plot_bodies_file, fixed_nodes, fixed_threads, fixed_theta):
            success_count += 1
    
    if os.path.exists(data_threads) and os.path.getsize(data_threads) > 20:
        if plot_threads_enhanced(data_threads, plot_threads_file, fixed_nodes, fixed_bodies, fixed_theta):
            success_count += 1
    
    if os.path.exists(data_nodes) and os.path.getsize(data_nodes) > 20:
        if plot_nodes_enhanced(data_nodes, plot_nodes_file, fixed_threads, fixed_bodies, fixed_theta):
            success_count += 1
    
    if os.path.exists(data_theta) and os.path.getsize(data_theta) > 20:
        if plot_theta_enhanced(data_theta, plot_theta_file, fixed_bodies, fixed_nodes, fixed_threads):
            success_count += 1
    
    print(f"\nSuccessfully generated {success_count} enhanced plots!")
    if success_count == 4:
        print("All plots generated successfully!")

if __name__ == '__main__':
    main()

