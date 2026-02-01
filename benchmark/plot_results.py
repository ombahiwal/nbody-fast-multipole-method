#!/usr/bin/env python3
"""
Generate performance analysis plots from benchmark data files.
Usage: python3 plot_results.py <benchmark_directory>
"""

import sys
import os
import json
import matplotlib.pyplot as plt
import numpy as np


def load_meta(benchmark_dir):
    meta_path = os.path.join(benchmark_dir, "benchmark_meta.json")
    if not os.path.exists(meta_path):
        return {}
    try:
        with open(meta_path, "r", encoding="utf-8") as handle:
            return json.load(handle)
    except Exception:
        return {}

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

def plot_bodies(data_file, output_file, meta):
    """Plot runtime vs number of bodies"""
    data = np.loadtxt(data_file, skiprows=1)
    bodies, nodes, threads, time = data[:, 0], data[:, 1], data[:, 2], data[:, 3]
    
    fig, ax = plt.subplots(figsize=(12, 8), dpi=150)
    ax.plot(bodies, time, 'o-', linewidth=2, markersize=8, color='blue')
    ax.set_xlabel('Number of Bodies', fontsize=12)
    ax.set_ylabel('Simulation Time (s)', fontsize=12)
    accuracy_label = meta.get("accuracy_label")
    accuracy_value = meta.get("accuracy_value")
    subtitle = f"MPI Nodes: {int(nodes[0])}, OpenMP Threads: {int(threads[0])}"
    if accuracy_label is not None and accuracy_value is not None:
        subtitle += f", {accuracy_label}: {accuracy_value}"
    ax.set_title(f'Runtime vs. Number of Bodies\n({subtitle})', fontsize=14)
    ax.set_xscale('log')
    ax.grid(True, alpha=0.3)
    ax.set_yscale('log')
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated: {output_file}")

def plot_threads(data_file, output_file, meta):
    """Plot runtime vs OpenMP threads"""
    data = np.loadtxt(data_file, skiprows=1)
    nodes, threads, time = data[:, 0], data[:, 1], data[:, 2]
    
    fig, ax = plt.subplots(figsize=(12, 8), dpi=150)
    ax.plot(threads, time, 'o-', linewidth=2, markersize=8, color='green')
    ax.set_xlabel('OpenMP Threads', fontsize=12)
    ax.set_ylabel('Simulation Time (s)', fontsize=12)
    accuracy_label = meta.get("accuracy_label")
    accuracy_value = meta.get("accuracy_value")
    subtitle = f"MPI Nodes: {int(nodes[0])}, Bodies: fixed"
    if accuracy_label is not None and accuracy_value is not None:
        subtitle += f", {accuracy_label}: {accuracy_value}"
    ax.set_title(f'Runtime vs. OpenMP Threads\n({subtitle})', fontsize=14)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated: {output_file}")

def plot_nodes(data_file, output_file, meta):
    """Plot runtime vs MPI nodes"""
    data = np.loadtxt(data_file, skiprows=1)
    threads, nodes, time = data[:, 0], data[:, 1], data[:, 2]
    
    fig, ax = plt.subplots(figsize=(12, 8), dpi=150)
    ax.plot(nodes, time, 'o-', linewidth=2, markersize=8, color='red')
    ax.set_xlabel('MPI Nodes', fontsize=12)
    ax.set_ylabel('Simulation Time (s)', fontsize=12)
    accuracy_label = meta.get("accuracy_label")
    accuracy_value = meta.get("accuracy_value")
    subtitle = f"OpenMP Threads: {int(threads[0])}, Bodies: fixed"
    if accuracy_label is not None and accuracy_value is not None:
        subtitle += f", {accuracy_label}: {accuracy_value}"
    ax.set_title(f'Runtime vs. MPI Nodes\n({subtitle})', fontsize=14)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated: {output_file}")

def plot_theta(data_file, output_file, meta):
    """Plot runtime and mean relative acceleration error vs accuracy"""
    data = np.loadtxt(data_file, skiprows=1)
    theta, runtime, distance_diff = data[:, 0], data[:, 1], data[:, 2]
    accuracy_label = meta.get("accuracy_label", "theta")
    
    fig, ax1 = plt.subplots(figsize=(12, 8), dpi=150)
    ax2 = ax1.twinx()
    
    line1 = ax1.plot(theta, runtime, 'o-', linewidth=2, markersize=8, color='blue', label='Runtime')
    line2 = ax2.plot(theta, distance_diff, 's-', linewidth=2, markersize=8, color='red', label='Mean Rel Acc Err')
    
    ax1.set_xlabel(f'{accuracy_label}', fontsize=12)
    ax1.set_ylabel('Simulation Time (s)', fontsize=12, color='blue')
    ax2.set_ylabel('Mean Relative Acceleration Error', fontsize=12, color='red')
    ax1.set_title(f'Runtime and Distance Sum Difference vs. {accuracy_label}', fontsize=14)
    
    ax1.tick_params(axis='y', labelcolor='blue')
    ax2.tick_params(axis='y', labelcolor='red')
    ax1.grid(True, alpha=0.3)
    
    # Combine legends
    lines = line1 + line2
    labels = [l.get_label() for l in lines]
    ax1.legend(lines, labels, loc='upper left')
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Generated: {output_file}")

def main():
    if len(sys.argv) < 2:
        print("Usage: python3 plot_results.py <benchmark_directory>")
        sys.exit(1)
    
    benchmark_dir = sys.argv[1]
    
    if not os.path.isdir(benchmark_dir):
        print(f"Error: Directory '{benchmark_dir}' not found")
        sys.exit(1)
    
    data_bodies = os.path.join(benchmark_dir, 'data_bodies.dat')
    data_threads = os.path.join(benchmark_dir, 'data_threads.dat')
    data_nodes = os.path.join(benchmark_dir, 'data_nodes.dat')
    data_theta = resolve_accuracy_data(benchmark_dir, meta)
    
    plot_bodies_file = os.path.join(benchmark_dir, 'plot_bodies.png')
    plot_threads_file = os.path.join(benchmark_dir, 'plot_threads.png')
    plot_nodes_file = os.path.join(benchmark_dir, 'plot_nodes.png')
    plot_theta_file = os.path.join(benchmark_dir, 'plot_theta.png')
    
    meta = load_meta(benchmark_dir)

    if os.path.exists(data_bodies) and os.path.getsize(data_bodies) > 20:
        plot_bodies(data_bodies, plot_bodies_file, meta)
    
    if os.path.exists(data_threads) and os.path.getsize(data_threads) > 20:
        plot_threads(data_threads, plot_threads_file, meta)
    
    if os.path.exists(data_nodes) and os.path.getsize(data_nodes) > 20:
        plot_nodes(data_nodes, plot_nodes_file, meta)
    
    if data_theta and os.path.getsize(data_theta) > 20:
        plot_theta(data_theta, plot_theta_file, meta)
    
    print("All plots generated!")

if __name__ == '__main__':
    main()
