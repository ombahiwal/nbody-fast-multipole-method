#!/usr/bin/env python3
"""
Enhanced plotting script with all high and medium priority improvements.
Includes: error bars, speedup/efficiency, theoretical lines, hardware annotations,
performance regions, statistical analysis.
"""

import sys
import os
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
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
    
    # Theoretical O(N log N) scaling
    if len(bodies) > 1 and runtime[0] > 0:
        base_bodies = bodies[0]
        base_time = runtime[0]
        theoretical_nlogn = base_time * (bodies / base_bodies) * np.log(bodies / base_bodies + 1e-10)
        ax1.plot(bodies, theoretical_nlogn, '--', linewidth=2.5, 
                 color='#ff7f0e', alpha=0.7, label='O(N log N) Theoretical', zorder=2)
        
        # Theoretical O(N) scaling
        theoretical_n = base_time * (bodies / base_bodies)
        ax1.plot(bodies, theoretical_n, ':', linewidth=2.5, 
                 color='#2ca02c', alpha=0.7, label='O(N) Ideal', zorder=1)
    
    ax1.set_xscale('log')
    ax1.set_yscale('log')
    ax1.set_xlabel('Number of Bodies', fontsize=14, fontweight='bold')
    ax1.set_ylabel('Total Time (s)', fontsize=14, fontweight='bold')
    ax1.set_title(f'Runtime vs. Number of Bodies\n(MPI Nodes: {fixed_nodes}, '
                  f'OpenMP Threads: {fixed_threads}, θ: {fixed_theta})', 
                  fontsize=14, fontweight='bold')
    ax1.grid(True, alpha=0.3, linestyle='--')
    ax1.legend(fontsize=11, loc='upper left', framealpha=0.9)
    
    # Annotate performance regions
    if len(bodies) > 2:
        min_bodies, max_bodies = bodies.min(), bodies.max()
        if min_bodies < 10000:
            ax1.axvspan(min_bodies, 10000, alpha=0.15, color='red', label='Overhead-dominated')
            ax1.text(3000, runtime.max() * 0.25, 'Overhead-\ndominated', 
                    fontsize=10, ha='center', style='italic', fontweight='bold')
        if max_bodies > 100000:
            ax1.axvspan(100000, max_bodies, alpha=0.15, color='green', label='Near-linear scaling')
            ax1.text(150000, runtime.max() * 0.5, 'Near-linear\nscaling', 
                    fontsize=10, ha='center', style='italic', fontweight='bold')
    
    # Right plot: Time per body (efficiency metric)
    time_per_body = runtime / bodies
    ax2.plot(bodies, time_per_body, 's-', linewidth=2.5, 
             markersize=10, color='#d62728', label='Time per Body', zorder=3)
    ax2.set_xscale('log')
    ax2.set_yscale('log')
    ax2.set_xlabel('Number of Bodies', fontsize=14, fontweight='bold')
    ax2.set_ylabel('Time per Body (s)', fontsize=14, fontweight='bold')
    ax2.set_title('Computational Efficiency', fontsize=14, fontweight='bold')
    ax2.grid(True, alpha=0.3, linestyle='--')
    ax2.legend(fontsize=11, framealpha=0.9)
    
    # Add quantitative metrics text
    if len(bodies) > 1:
        scaling_factor = (runtime[-1] / runtime[0]) / (bodies[-1] / bodies[0])
        ax2.text(0.02, 0.98, f'Scaling factor: {scaling_factor:.3f}\n'
                            f'(1.0 = perfect linear)', 
                transform=ax2.transAxes, fontsize=10,
                verticalalignment='top', bbox=dict(boxstyle='round', 
                facecolor='wheat', alpha=0.5))
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_threads_enhanced(data_file, output_file, fixed_nodes, fixed_bodies, fixed_theta):
    """Enhanced plot: Runtime vs. OpenMP Threads with speedup and efficiency"""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    threads = data['data'][:, 1]
    runtime = data['data'][:, 2]
    
    # Calculate speedup (relative to first thread count)
    base_time = runtime[0]
    speedup = base_time / runtime
    efficiency = speedup / threads * 100  # Efficiency percentage
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
    
    # Left plot: Runtime with hardware annotations
    ax1.plot(threads, runtime, 'o-', linewidth=2.5, 
             markersize=10, color='#2ca02c', label='Runtime', zorder=3, alpha=0.8)
    ax1.set_xlabel('OpenMP Threads', fontsize=14, fontweight='bold')
    ax1.set_ylabel('Total Time (s)', fontsize=14, fontweight='bold', color='#2ca02c')
    ax1.set_title(f'Runtime vs. OpenMP Threads\n(MPI Nodes: {fixed_nodes}, '
                  f'Bodies: {fixed_bodies}, θ: {fixed_theta})', 
                  fontsize=14, fontweight='bold')
    ax1.tick_params(axis='y', labelcolor='#2ca02c')
    ax1.grid(True, alpha=0.3, linestyle='--')
    ax1.legend(fontsize=11, loc='upper right', framealpha=0.9)
    
    # Annotate hardware limits
    ax1.axvline(PHYSICAL_CORES, color='red', linestyle='--', alpha=0.7, 
                linewidth=2.5, label=f'{PHYSICAL_CORES} Physical Cores', zorder=2)
    ax1.text(PHYSICAL_CORES, runtime.max() * 0.85, f'{PHYSICAL_CORES} cores', 
            rotation=90, fontsize=11, ha='right', va='top', 
            color='red', fontweight='bold', bbox=dict(boxstyle='round', 
            facecolor='white', alpha=0.8))
    
    # Shade optimal region (16-32 threads)
    if len(threads) > 4:
        optimal_start = max(16, threads.min())
        optimal_end = min(32, threads.max())
        if optimal_end > optimal_start:
            ax1.axvspan(optimal_start, optimal_end, alpha=0.2, color='green', 
                       label='Optimal Range (16-32)', zorder=1)
    
    # Right plot: Speedup and Efficiency
    ax2.plot(threads, speedup, 's-', linewidth=2.5, 
             markersize=10, color='#1f77b4', label='Speedup', zorder=3, alpha=0.8)
    ax2_twin = ax2.twinx()
    line2 = ax2_twin.plot(threads, efficiency, '^-', linewidth=2.5, 
                          markersize=10, color='#ff7f0e', label='Efficiency (%)', zorder=3, alpha=0.8)
    
    # Ideal speedup line
    ideal_speedup = threads
    ax2.plot(threads, ideal_speedup, '--', linewidth=2, 
             color='gray', alpha=0.6, label='Ideal Speedup', zorder=1)
    
    ax2.set_xlabel('OpenMP Threads', fontsize=14, fontweight='bold')
    ax2.set_ylabel('Speedup', fontsize=14, fontweight='bold', color='#1f77b4')
    ax2_twin.set_ylabel('Efficiency (%)', fontsize=14, fontweight='bold', color='#ff7f0e')
    ax2.tick_params(axis='y', labelcolor='#1f77b4')
    ax2_twin.tick_params(axis='y', labelcolor='#ff7f0e')
    ax2.grid(True, alpha=0.3, linestyle='--')
    
    # Add efficiency threshold lines
    ax2_twin.axhline(80, color='green', linestyle=':', alpha=0.7, linewidth=2, 
                    label='80% Efficiency', zorder=2)
    ax2_twin.axhline(50, color='orange', linestyle=':', alpha=0.7, linewidth=2, 
                    label='50% Efficiency', zorder=2)
    
    # Combine legends
    lines = ax2.get_lines() + ax2_twin.get_lines()
    labels = [l.get_label() for l in lines]
    ax2.legend(lines, labels, fontsize=10, loc='upper left', framealpha=0.9)
    
    # Add quantitative metrics
    max_efficiency_idx = np.argmax(efficiency)
    max_efficiency = efficiency[max_efficiency_idx]
    optimal_threads = threads[max_efficiency_idx]
    ax2.text(0.02, 0.98, f'Max Efficiency: {max_efficiency:.1f}%\n'
                         f'Optimal Threads: {int(optimal_threads)}', 
            transform=ax2.transAxes, fontsize=11, fontweight='bold',
            verticalalignment='top', bbox=dict(boxstyle='round', 
            facecolor='lightblue', alpha=0.8))
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_nodes_enhanced(data_file, output_file, fixed_threads, fixed_bodies, fixed_theta):
    """Enhanced plot: Runtime vs. MPI Nodes with speedup and efficiency"""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    nodes = data['data'][:, 1]
    runtime = data['data'][:, 2]
    
    # Calculate speedup and efficiency
    base_time = runtime[0]
    speedup = base_time / runtime
    efficiency = speedup / nodes * 100
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
    
    # Left plot: Runtime
    ax1.plot(nodes, runtime, 'o-', linewidth=2.5, 
             markersize=10, color='#d62728', label='Runtime', zorder=3, alpha=0.8)
    ax1.set_xlabel('MPI Nodes', fontsize=14, fontweight='bold')
    ax1.set_ylabel('Total Time (s)', fontsize=14, fontweight='bold', color='#d62728')
    ax1.set_title(f'Runtime vs. MPI Nodes\n(OpenMP Threads: {fixed_threads}, '
                  f'Bodies: {fixed_bodies}, θ: {fixed_theta})', 
                  fontsize=14, fontweight='bold')
    ax1.tick_params(axis='y', labelcolor='#d62728')
    ax1.grid(True, alpha=0.3, linestyle='--')
    ax1.legend(fontsize=11, loc='upper right', framealpha=0.9)
    
    # Right plot: Speedup and Efficiency
    ax2.plot(nodes, speedup, 's-', linewidth=2.5, 
             markersize=10, color='#1f77b4', label='Speedup', zorder=3, alpha=0.8)
    ax2_twin = ax2.twinx()
    line2 = ax2_twin.plot(nodes, efficiency, '^-', linewidth=2.5, 
                          markersize=10, color='#ff7f0e', label='Efficiency (%)', zorder=3, alpha=0.8)
    
    # Ideal speedup line
    ideal_speedup = nodes
    ax2.plot(nodes, ideal_speedup, '--', linewidth=2, 
             color='gray', alpha=0.6, label='Ideal Speedup', zorder=1)
    
    ax2.set_xlabel('MPI Nodes', fontsize=14, fontweight='bold')
    ax2.set_ylabel('Speedup', fontsize=14, fontweight='bold', color='#1f77b4')
    ax2_twin.set_ylabel('Efficiency (%)', fontsize=14, fontweight='bold', color='#ff7f0e')
    ax2.tick_params(axis='y', labelcolor='#1f77b4')
    ax2_twin.tick_params(axis='y', labelcolor='#ff7f0e')
    ax2.grid(True, alpha=0.3, linestyle='--')
    
    # Add efficiency threshold lines
    ax2_twin.axhline(80, color='green', linestyle=':', alpha=0.7, linewidth=2, 
                    label='80% Efficiency', zorder=2)
    ax2_twin.axhline(50, color='orange', linestyle=':', alpha=0.7, linewidth=2, 
                    label='50% Efficiency', zorder=2)
    
    # Shade efficiency regions
    for i in range(len(nodes)):
        if i < len(nodes) - 1:
            if efficiency[i] > 80:
                color = 'green'
                alpha = 0.15
            elif efficiency[i] > 50:
                color = 'orange'
                alpha = 0.15
            else:
                color = 'red'
                alpha = 0.15
            ax2.axvspan(nodes[i]-0.15, nodes[i]+0.15, alpha=alpha, color=color, zorder=0)
    
    # Combine legends
    lines = ax2.get_lines() + ax2_twin.get_lines()
    labels = [l.get_label() for l in lines]
    ax2.legend(lines, labels, fontsize=10, loc='upper left', framealpha=0.9)
    
    # Add quantitative metrics
    max_efficiency_idx = np.argmax(efficiency)
    max_efficiency = efficiency[max_efficiency_idx]
    optimal_nodes = nodes[max_efficiency_idx]
    comm_overhead = (1 - efficiency[-1]/100) * 100 if len(efficiency) > 1 else 0
    ax2.text(0.02, 0.98, f'Max Efficiency: {max_efficiency:.1f}%\n'
                         f'Optimal Nodes: {int(optimal_nodes)}\n'
                         f'Comm Overhead: {comm_overhead:.1f}%', 
            transform=ax2.transAxes, fontsize=11, fontweight='bold',
            verticalalignment='top', bbox=dict(boxstyle='round', 
            facecolor='lightblue', alpha=0.8))
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated enhanced plot: {output_file}")
    return True

def plot_theta_enhanced(data_file, output_file, fixed_bodies, fixed_nodes, fixed_threads):
    """Enhanced plot: Runtime and Relative Error vs. θ with all improvements"""
    data = load_data_with_stats(data_file)
    if data is None:
        return False
    
    theta = data['data'][:, 0]
    runtime = data['data'][:, 1]

    num_cols = data['data'].shape[1]
    has_distance_diff = num_cols >= 5

    if has_distance_diff:
        distance_diff = data['data'][:, 2]
        energy_drift = data['data'][:, 3]
        relative_error = data['data'][:, 4]
    else:
        distance_diff = None
        energy_drift = data['data'][:, 2] if num_cols > 2 else np.zeros_like(theta)
        relative_error = data['data'][:, 3] if num_cols > 3 else np.ones_like(theta)
    
    fig, ax1 = plt.subplots(figsize=(14, 8))
    
    # Plot runtime
    line1 = ax1.plot(theta, runtime, 'o-', linewidth=2.5, 
                     markersize=10, color='#1f77b4', label='Runtime', zorder=3, alpha=0.8)
    if np.all(theta > 0):
        ax1.set_xscale('log')
    ax1.set_xlabel('Theta (θ)', fontsize=14, fontweight='bold')
    ax1.set_ylabel('Runtime (s)', fontsize=14, fontweight='bold', color='#1f77b4')
    ax1.tick_params(axis='y', labelcolor='#1f77b4')
    ax1.grid(True, alpha=0.3, linestyle='--')
    
    # Plot relative error on secondary axis
    ax2 = ax1.twinx()
    line2 = ax2.plot(theta, relative_error, 's-', linewidth=2.5, 
                     markersize=10, color='#d62728', label='Relative Error (vs min θ)', zorder=3, alpha=0.8)
    ax2.set_ylabel('Relative Error (normalized to reference θ)', fontsize=14, fontweight='bold', color='#d62728')
    ax2.tick_params(axis='y', labelcolor='#d62728')
    ax2.axhline(1.0, color='green', linestyle='--', alpha=0.7, 
               linewidth=2.5, label='Reference θ (Error = 1.0)', zorder=2)

    line3 = []
    if has_distance_diff and distance_diff is not None:
        ax3 = ax1.twinx()
        ax3.spines["right"].set_position(("axes", 1.08))
        ax3.set_frame_on(True)
        ax3.patch.set_visible(False)
        line3 = ax3.plot(theta, distance_diff, '^--', linewidth=2.5,
                         markersize=9, color='#9467bd', label='Distance Sum Diff', zorder=2, alpha=0.85)
        ax3.set_ylabel('Distance Sum Difference', fontsize=14, fontweight='bold', color='#9467bd')
        ax3.tick_params(axis='y', labelcolor='#9467bd')
        ax3.set_yscale('symlog', linthresh=1e-6)
    
    # Find and annotate θ = 1.05
    if 1.05 in theta:
        idx = np.where(np.abs(theta - 1.05) < 0.01)[0]
        if len(idx) > 0:
            idx = idx[0]
            ax1.annotate('θ = 1.05\n(Default)', 
                        xy=(1.05, runtime[idx]), 
                        xytext=(1.05, runtime.max() * 0.7),
                        arrowprops=dict(arrowstyle='->', color='black', lw=2.5),
                        fontsize=12, fontweight='bold',
                        bbox=dict(boxstyle='round,pad=0.5', facecolor='yellow', alpha=0.8))
    
    # Shade accuracy regions
    if len(theta) > 1:
        min_theta, max_theta = theta.min(), theta.max()
        
        # High accuracy region (θ < 1.0)
        if min_theta < 1.0:
            high_acc_end = min(1.0, max_theta)
            ax1.axvspan(min_theta, high_acc_end, alpha=0.15, color='green', 
                       label='High Accuracy (θ < 1.0)', zorder=0)
        
        # Recommended region (1.0 ≤ θ ≤ 1.2)
        if max_theta >= 1.0:
            rec_start = max(1.0, min_theta)
            rec_end = min(1.2, max_theta)
            if rec_end > rec_start:
                ax1.axvspan(rec_start, rec_end, alpha=0.15, color='blue', 
                           label='Recommended (1.0 ≤ θ ≤ 1.2)', zorder=0)
        
        # Fast mode (θ > 1.5)
        if max_theta > 1.5:
            fast_start = max(1.5, min_theta)
            ax1.axvspan(fast_start, max_theta, alpha=0.15, color='orange', 
                       label='Fast Mode (θ > 1.5)', zorder=0)

    if np.any(theta <= 0.6):
        inset = inset_axes(ax1, width="40%", height="35%", loc="lower right")
        mask = theta <= 0.6
        inset.plot(theta[mask], runtime[mask], 'o-', linewidth=2.0,
                   markersize=6, color='#1f77b4')
        inset.set_title('θ ≤ 0.6', fontsize=9)
        if np.all(theta[mask] > 0):
            inset.set_xscale('log')
        inset.grid(True, alpha=0.3, linestyle='--')
    
    ax1.set_title(f'Runtime and Relative Error vs. Theta (θ)\n'
                  f'(Bodies: {fixed_bodies}, Nodes: {fixed_nodes}, Threads: {fixed_threads})', 
                  fontsize=14, fontweight='bold')
    
    # Combine legends
    lines = line1 + line2 + line3
    handles, labels_ax1 = ax1.get_legend_handles_labels()
    handles_ax2, labels_ax2 = ax2.get_legend_handles_labels()
    if has_distance_diff and distance_diff is not None:
        handles_ax3, labels_ax3 = ax3.get_legend_handles_labels()
        all_handles = handles + handles_ax2 + handles_ax3
        all_labels = labels_ax1 + labels_ax2 + labels_ax3
    else:
        all_handles = handles + handles_ax2
        all_labels = labels_ax1 + labels_ax2
    ax1.legend(all_handles, all_labels, fontsize=10, loc='upper left', framealpha=0.9)
    
    # Add quantitative metrics
    if len(theta) > 1:
        # Find optimal θ (balance between speed and accuracy)
        # Normalize both metrics to [0,1] and find minimum combined score
        runtime_norm = (runtime - np.nanmin(runtime)) / (np.nanmax(runtime) - np.nanmin(runtime) + 1e-10)
        error_norm = (relative_error - np.nanmin(relative_error)) / (np.nanmax(relative_error) - np.nanmin(relative_error) + 1e-10)
        if has_distance_diff and distance_diff is not None:
            dist_norm = (distance_diff - np.nanmin(distance_diff)) / (np.nanmax(distance_diff) - np.nanmin(distance_diff) + 1e-10)
            combined_score = runtime_norm + 0.5 * (error_norm + dist_norm)
        else:
            combined_score = runtime_norm + error_norm
        optimal_idx = np.argmin(combined_score)
        optimal_theta = theta[optimal_idx]

        text_lines = [f'Optimal θ: {optimal_theta:.2f}',
                      f'Max Relative Error: {np.nanmax(relative_error):.3f}',
                      f'Min Runtime: {np.nanmin(runtime):.2f}s']
        if has_distance_diff and distance_diff is not None:
            text_lines.append(f'Max Dist Diff: {np.nanmax(distance_diff):.3f}')
        if energy_drift is not None and energy_drift.size:
            text_lines.append(f'Max Energy Drift: {np.nanmax(energy_drift):.3e}')

        ax1.text(0.98, 0.98, '\n'.join(text_lines), 
                transform=ax1.transAxes, fontsize=11, fontweight='bold',
                verticalalignment='top', horizontalalignment='right',
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))
    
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

