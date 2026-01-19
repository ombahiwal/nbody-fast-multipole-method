#!/usr/bin/env python3
"""
Enhanced plotting script for performance analysis diagrams.
Includes statistical analysis, theoretical scaling, and improved visualizations.
"""

import sys
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import json

def load_data_with_stats(data_file, num_runs=1):
    """Load data file, handling both single and multiple runs"""
    try:
        data = np.loadtxt(data_file, skiprows=1)
        if len(data.shape) == 1:
            data = data.reshape(1, -1)
        
        # If single run, return as-is
        if num_runs == 1:
            return {
                'mean': data,
                'std': np.zeros_like(data),
                'min': data,
                'max': data
            }
        
        # For multiple runs, calculate statistics
        # This assumes data is organized as [config1_run1, config1_run2, ..., config2_run1, ...]
        # For now, we'll handle single-run case
        return {
            'mean': data,
            'std': np.zeros_like(data),
            'min': data,
            'max': data
        }
    except Exception as e:
        print(f"Error loading {data_file}: {e}")
        return None


def resolve_accuracy_data(benchmark_dir, meta):
    accuracy_label = str(meta.get("accuracy_label", "")).lower()
    method = str(meta.get("method", "")).lower()
    prefer_order = method == "fmm" or accuracy_label == "order"
    candidates = ["data_order.dat", "data_theta.dat"] if prefer_order else ["data_theta.dat", "data_order.dat"]
    for name in candidates:
        path = os.path.join(benchmark_dir, name)
        if os.path.exists(path):
            return path
    return None

def plot_bodies_enhanced(data_file, output_file, fixed_nodes, fixed_threads, accuracy_label, accuracy_value):
    """Enhanced plot: Runtime vs. Number of Bodies"""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    bodies = data['mean'][:, 0]
    runtime = data['mean'][:, 3]
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
    
    # Left plot: Runtime with theoretical lines
    ax1.errorbar(bodies, runtime, fmt='o-', linewidth=2.5, 
                 markersize=10, color='#1f77b4', capsize=5, 
                 capthick=2, label='Measured Runtime', zorder=3)
    
    # Theoretical O(N log N) scaling
    if len(bodies) > 1:
        # Normalize to first data point
        base_bodies = bodies[0]
        base_time = runtime[0]
        theoretical_nlogn = base_time * (bodies / base_bodies) * np.log(bodies / base_bodies + 1e-10)
        ax1.plot(bodies, theoretical_nlogn, '--', linewidth=2, 
                 color='#ff7f0e', alpha=0.7, label='O(N log N) Theoretical', zorder=2)
        
        # Theoretical O(N) scaling
        theoretical_n = base_time * (bodies / base_bodies)
        ax1.plot(bodies, theoretical_n, ':', linewidth=2, 
                 color='#2ca02c', alpha=0.7, label='O(N) Ideal', zorder=1)
    
    ax1.set_xscale('log')
    ax1.set_yscale('log')
    ax1.set_xlabel('Number of Bodies', fontsize=14, fontweight='bold')
    ax1.set_ylabel('Simulation Time (s)', fontsize=14, fontweight='bold')
    ax1.set_title(f'Runtime vs. Number of Bodies\n(MPI Nodes: {fixed_nodes}, '
                  f'OpenMP Threads: {fixed_threads}, {accuracy_label}: {accuracy_value})', 
                  fontsize=14, fontweight='bold')
    ax1.grid(True, alpha=0.3, linestyle='--')
    ax1.legend(fontsize=11, loc='upper left')
    
    # Annotate regions
    if len(bodies) > 2:
        min_bodies, max_bodies = bodies.min(), bodies.max()
        if min_bodies < 10000:
            ax1.axvspan(min_bodies, 10000, alpha=0.1, color='red')
            ax1.text(3000, runtime.max() * 0.3, 'Overhead-\ndominated', 
                    fontsize=10, ha='center', style='italic')
        if max_bodies > 100000:
            ax1.axvspan(100000, max_bodies, alpha=0.1, color='green')
            ax1.text(150000, runtime.max() * 0.5, 'Near-linear\nscaling', 
                    fontsize=10, ha='center', style='italic')
    
    # Right plot: Time per body (efficiency)
    time_per_body = runtime / bodies
    ax2.plot(bodies, time_per_body, 's-', linewidth=2.5, 
             markersize=10, color='#d62728', label='Time per Body')
    ax2.set_xscale('log')
    ax2.set_yscale('log')
    ax2.set_xlabel('Number of Bodies', fontsize=14, fontweight='bold')
    ax2.set_ylabel('Time per Body (s)', fontsize=14, fontweight='bold')
    ax2.set_title('Computational Efficiency', fontsize=14, fontweight='bold')
    ax2.grid(True, alpha=0.3, linestyle='--')
    ax2.legend(fontsize=11)
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_threads_enhanced(data_file, output_file, fixed_nodes, fixed_bodies, accuracy_label, accuracy_value):
    """Enhanced plot: Runtime vs. OpenMP Threads with speedup"""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    threads = data['mean'][:, 1]
    runtime = data['mean'][:, 2]
    
    # Calculate speedup (relative to first thread count)
    base_time = runtime[0]
    speedup = base_time / runtime
    efficiency = speedup / threads * 100  # Efficiency percentage
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
    
    # Left plot: Runtime
    ax1.plot(threads, runtime, 'o-', linewidth=2.5, 
             markersize=10, color='#2ca02c', label='Runtime', zorder=3)
    ax1.set_xlabel('OpenMP Threads', fontsize=14, fontweight='bold')
    ax1.set_ylabel('Simulation Time (s)', fontsize=14, fontweight='bold', color='#2ca02c')
    ax1.set_title(f'Runtime vs. OpenMP Threads\n(MPI Nodes: {fixed_nodes}, '
                  f'Bodies: {fixed_bodies}, {accuracy_label}: {accuracy_value})', 
                  fontsize=14, fontweight='bold')
    ax1.tick_params(axis='y', labelcolor='#2ca02c')
    ax1.grid(True, alpha=0.3, linestyle='--')
    ax1.legend(fontsize=11, loc='upper right')
    
    # Annotate hardware limits (example values)
    ax1.axvline(32, color='red', linestyle='--', alpha=0.5, linewidth=2, label='Physical Cores')
    ax1.text(32, runtime.max() * 0.9, '32 cores', rotation=90, 
            fontsize=10, ha='right', va='top', color='red')
    
    # Shade optimal region
    if len(threads) > 4:
        optimal_start = max(16, threads.min())
        optimal_end = min(32, threads.max())
        ax1.axvspan(optimal_start, optimal_end, alpha=0.15, color='green', label='Optimal Range')
    
    # Right plot: Speedup and Efficiency
    ax2_twin = ax1.twinx()
    line1 = ax2.plot(threads, speedup, 's-', linewidth=2.5, 
                     markersize=10, color='#1f77b4', label='Speedup')
    line2 = ax2.plot(threads, efficiency, '^-', linewidth=2.5, 
                     markersize=10, color='#ff7f0e', label='Efficiency (%)')
    
    # Ideal speedup line
    ideal_speedup = threads
    ax2.plot(threads, ideal_speedup, '--', linewidth=2, 
             color='gray', alpha=0.5, label='Ideal Speedup', zorder=1)
    
    ax2.set_xlabel('OpenMP Threads', fontsize=14, fontweight='bold')
    ax2.set_ylabel('Speedup / Efficiency', fontsize=14, fontweight='bold')
    ax2.grid(True, alpha=0.3, linestyle='--')
    ax2.legend(fontsize=11, loc='upper left')
    
    # Add efficiency threshold lines
    ax2.axhline(80, color='green', linestyle=':', alpha=0.5, linewidth=1)
    ax2.axhline(50, color='orange', linestyle=':', alpha=0.5, linewidth=1)
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_nodes_enhanced(data_file, output_file, fixed_threads, fixed_bodies, accuracy_label, accuracy_value):
    """Enhanced plot: Runtime vs. MPI Nodes with speedup and efficiency"""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    nodes = data['mean'][:, 1]
    runtime = data['mean'][:, 2]
    
    # Calculate speedup and efficiency
    base_time = runtime[0]
    speedup = base_time / runtime
    efficiency = speedup / nodes * 100
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
    
    # Left plot: Runtime
    ax1.plot(nodes, runtime, 'o-', linewidth=2.5, 
             markersize=10, color='#d62728', label='Runtime', zorder=3)
    ax1.set_xlabel('MPI Nodes', fontsize=14, fontweight='bold')
    ax1.set_ylabel('Simulation Time (s)', fontsize=14, fontweight='bold', color='#d62728')
    ax1.set_title(f'Runtime vs. MPI Nodes\n(OpenMP Threads: {fixed_threads}, '
                  f'Bodies: {fixed_bodies}, {accuracy_label}: {accuracy_value})', 
                  fontsize=14, fontweight='bold')
    ax1.tick_params(axis='y', labelcolor='#d62728')
    ax1.grid(True, alpha=0.3, linestyle='--')
    ax1.legend(fontsize=11, loc='upper right')
    
    # Right plot: Speedup and Efficiency
    ax2.plot(nodes, speedup, 's-', linewidth=2.5, 
             markersize=10, color='#1f77b4', label='Speedup', zorder=3)
    ax2_twin = ax2.twinx()
    line2 = ax2_twin.plot(nodes, efficiency, '^-', linewidth=2.5, 
                          markersize=10, color='#ff7f0e', label='Efficiency (%)')
    
    # Ideal speedup line
    ideal_speedup = nodes
    ax2.plot(nodes, ideal_speedup, '--', linewidth=2, 
             color='gray', alpha=0.5, label='Ideal Speedup', zorder=1)
    
    ax2.set_xlabel('MPI Nodes', fontsize=14, fontweight='bold')
    ax2.set_ylabel('Speedup', fontsize=14, fontweight='bold', color='#1f77b4')
    ax2_twin.set_ylabel('Efficiency (%)', fontsize=14, fontweight='bold', color='#ff7f0e')
    ax2.tick_params(axis='y', labelcolor='#1f77b4')
    ax2_twin.tick_params(axis='y', labelcolor='#ff7f0e')
    ax2.grid(True, alpha=0.3, linestyle='--')
    
    # Combine legends
    lines = ax2.get_lines() + ax2_twin.get_lines()
    labels = [l.get_label() for l in lines]
    ax2.legend(lines, labels, fontsize=11, loc='upper left')
    
    # Add efficiency threshold regions
    ax2_twin.axhline(80, color='green', linestyle=':', alpha=0.5, linewidth=1)
    ax2_twin.axhline(50, color='orange', linestyle=':', alpha=0.5, linewidth=1)
    
    # Shade efficiency regions
    for i, eff in enumerate(efficiency):
        if eff > 80:
            color = 'green'
            alpha = 0.1
        elif eff > 50:
            color = 'orange'
            alpha = 0.1
        else:
            color = 'red'
            alpha = 0.1
        if i < len(nodes) - 1:
            ax2.axvspan(nodes[i], nodes[i+1], alpha=alpha, color=color)
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_theta_enhanced(data_file, output_file, fixed_bodies, fixed_nodes, fixed_threads, accuracy_label):
    """Enhanced plot: Runtime and Distance Sum Difference vs. accuracy"""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    theta = data['mean'][:, 0]
    runtime = data['mean'][:, 1]
    distance_diff = data['mean'][:, 2]
    
    # Calculate relative error (if reference sum is available, estimate from data)
    # For now, use distance_diff directly
    
    fig, ax1 = plt.subplots(figsize=(12, 8))
    
    # Plot runtime
    line1 = ax1.plot(theta, runtime, 'o-', linewidth=2.5, 
                     markersize=10, color='#1f77b4', label='Runtime', zorder=3)
    ax1.set_xlabel(f'{accuracy_label}', fontsize=14, fontweight='bold')
    ax1.set_ylabel('Runtime (s)', fontsize=14, fontweight='bold', color='#1f77b4')
    ax1.tick_params(axis='y', labelcolor='#1f77b4')
    ax1.grid(True, alpha=0.3, linestyle='--')
    
    # Plot distance difference on secondary axis
    ax2 = ax1.twinx()
    line2 = ax2.plot(theta, distance_diff, 's-', linewidth=2.5, 
                     markersize=10, color='#d62728', label='Distance Sum Difference', zorder=3)
    ax2.set_ylabel('Distance Sum Difference', fontsize=14, fontweight='bold', color='#d62728')
    ax2.tick_params(axis='y', labelcolor='#d62728')
    
    # Find default value (theta-only)
    is_theta = accuracy_label.lower().startswith("theta") or "θ" in accuracy_label
    if is_theta and 1.05 in theta:
        idx = np.where(theta == 1.05)[0][0]
        ax1.annotate('θ = 1.05\n(Default)', 
                    xy=(1.05, runtime[idx]), 
                    xytext=(1.05, runtime.max() * 0.7),
                    arrowprops=dict(arrowstyle='->', color='black', lw=2),
                    fontsize=12, fontweight='bold',
                    bbox=dict(boxstyle='round,pad=0.5', facecolor='yellow', alpha=0.7))
    
    # Shade accuracy regions (theta-only heuristic)
    if len(theta) > 1 and is_theta:
        min_theta, max_theta = theta.min(), theta.max()
        
        # High accuracy region (θ < 1.0)
        if min_theta < 1.0:
            high_acc_end = min(1.0, max_theta)
            ax1.axvspan(min_theta, high_acc_end, alpha=0.15, color='green', label='High Accuracy')
        
        # Recommended region (1.0 ≤ θ ≤ 1.2)
        if max_theta >= 1.0:
            rec_start = max(1.0, min_theta)
            rec_end = min(1.2, max_theta)
            if rec_end > rec_start:
                ax1.axvspan(rec_start, rec_end, alpha=0.15, color='blue', label='Recommended')
        
        # Fast mode (θ > 1.5)
        if max_theta > 1.5:
            fast_start = max(1.5, min_theta)
            ax1.axvspan(fast_start, max_theta, alpha=0.15, color='orange', label='Fast Mode')
    
    # Add accuracy threshold line
    if distance_diff.max() > 0:
        threshold = distance_diff.max() * 0.01  # 1% of max error
        ax2.axhline(threshold, color='red', linestyle='--', alpha=0.5, linewidth=2, 
                   label='1% Error Threshold')
    
    ax1.set_title(f'Runtime and Distance Sum Difference vs. {accuracy_label}\n'
                  f'(Bodies: {fixed_bodies}, Nodes: {fixed_nodes}, Threads: {fixed_threads})', 
                  fontsize=14, fontweight='bold')
    
    # Combine legends
    lines = line1 + line2
    labels = [l.get_label() for l in lines]
    ax1.legend(lines, labels, fontsize=11, loc='upper left')
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def main():
    if len(sys.argv) < 2:
        print("Usage: python3 enhanced_plotter.py <benchmark_directory>")
        sys.exit(1)
    
    benchmark_dir = sys.argv[1]
    
    if not os.path.isdir(benchmark_dir):
        print(f"Error: Directory '{benchmark_dir}' not found")
        sys.exit(1)
    
    # Try to extract fixed parameters from directory name or use defaults
    # This is a simplified version - could be enhanced with config file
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
    
    data_bodies = os.path.join(benchmark_dir, 'data_bodies.dat')
    data_threads = os.path.join(benchmark_dir, 'data_threads.dat')
    data_nodes = os.path.join(benchmark_dir, 'data_nodes.dat')
    data_theta = resolve_accuracy_data(benchmark_dir, meta)
    
    plot_bodies_file = os.path.join(benchmark_dir, 'plot_bodies_enhanced.png')
    plot_threads_file = os.path.join(benchmark_dir, 'plot_threads_enhanced.png')
    plot_nodes_file = os.path.join(benchmark_dir, 'plot_nodes_enhanced.png')
    plot_theta_file = os.path.join(benchmark_dir, 'plot_theta_enhanced.png')
    
    if os.path.exists(data_bodies) and os.path.getsize(data_bodies) > 20:
        plot_bodies_enhanced(data_bodies, plot_bodies_file, fixed_nodes, fixed_threads, accuracy_label, accuracy_value)
    
    if os.path.exists(data_threads) and os.path.getsize(data_threads) > 20:
        plot_threads_enhanced(data_threads, plot_threads_file, fixed_nodes, fixed_bodies, accuracy_label, accuracy_value)
    
    if os.path.exists(data_nodes) and os.path.getsize(data_nodes) > 20:
        plot_nodes_enhanced(data_nodes, plot_nodes_file, fixed_threads, fixed_bodies, accuracy_label, accuracy_value)
    
    if data_theta and os.path.getsize(data_theta) > 20:
        plot_theta_enhanced(data_theta, plot_theta_file, fixed_bodies, fixed_nodes, fixed_threads, accuracy_label)
    
    print("All enhanced plots generated!")

if __name__ == '__main__':
    main()
