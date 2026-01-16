#!/usr/bin/env python3
"""
Enhanced Benchmarking Script with Statistics and Better Metrics

This script provides improved benchmarking capabilities:
- Multiple runs with statistical analysis
- Enhanced metrics collection
- JSON/CSV export
- Comparison tools
- Error handling and retry logic
"""

import argparse
import json
import subprocess
import sys
import time
import statistics
import os
from pathlib import Path
from datetime import datetime
from typing import Dict, List, Tuple, Optional
import re

class BenchmarkRunner:
    def __init__(self, simulate_binary: str, data_file: str, 
                 runs: int = 3, warmup: int = 1):
        self.simulate_binary = simulate_binary
        self.data_file = data_file
        self.runs = runs
        self.warmup = warmup
        self.results = []
        
    def run_simulation(self, bodies: int, nodes: int, threads: int, 
                      theta: float, **kwargs) -> Dict:
        """Run simulation and collect metrics"""
        env = os.environ.copy()
        env['OMP_NUM_THREADS'] = str(threads)
        
        # Build command
        cmd = [
            'mpirun', '-np', str(nodes),
            self.simulate_binary,
            '--file', kwargs.get('file', 'data/scenario2_300000.csv'),
            '--dt', kwargs.get('dt', '1h'),
            '--t_end', kwargs.get('t_end', '1d'),
            '--vs', kwargs.get('vs', '1d'),
            '--theta', str(theta),
            '--bodies', str(bodies)
        ]
        
        metrics_list = []
        
        # Warmup runs
        for _ in range(self.warmup):
            try:
                subprocess.run(cmd, env=env, capture_output=True, 
                              timeout=kwargs.get('timeout', 300))
            except subprocess.TimeoutExpired:
                pass
        
        # Actual benchmark runs
        for run_id in range(self.runs):
            start_time = time.time()
            try:
                result = subprocess.run(
                    cmd, env=env, capture_output=True, text=True,
                    timeout=kwargs.get('timeout', 300)
                )
                end_time = time.time()
                
                metrics = self.parse_output(result.stdout, result.stderr)
                metrics['wall_time'] = end_time - start_time
                metrics['run_id'] = run_id
                metrics['success'] = result.returncode == 0
                
                metrics_list.append(metrics)
                
            except subprocess.TimeoutExpired:
                metrics_list.append({
                    'run_id': run_id,
                    'success': False,
                    'error': 'timeout'
                })
            except Exception as e:
                metrics_list.append({
                    'run_id': run_id,
                    'success': False,
                    'error': str(e)
                })
        
        return self.compute_statistics(metrics_list)
    
    def parse_output(self, stdout: str, stderr: str) -> Dict:
        """Parse simulation output for metrics"""
        metrics = {}
        
        # Extract SIMULATION_TIME
        sim_time_match = re.search(r'SIMULATION_TIME:\s*([\d.]+)', stdout)
        if sim_time_match:
            metrics['simulation_time'] = float(sim_time_match.group(1))
        
        # Extract TOTAL_TIME
        total_time_match = re.search(r'TOTAL_TIME:\s*([\d.]+)', stdout)
        if total_time_match:
            metrics['total_time'] = float(total_time_match.group(1))
        
        # Extract SUMMED_DIST
        dist_match = re.search(r'SUMMED_DIST:\s*([\d.-]+)\s+([\d.-]+)\s+([\d.-]+)', stdout)
        if dist_match:
            metrics['summed_dist'] = {
                'dx': float(dist_match.group(1)),
                'dy': float(dist_match.group(2)),
                'dz': float(dist_match.group(3))
            }

        # Extract energy diagnostics
        energy_match = re.search(r'INITIAL_ENERGY:\s*([-\deE.+]+)', stdout)
        if energy_match:
            metrics['initial_energy'] = float(energy_match.group(1))

        final_energy_match = re.search(r'FINAL_ENERGY:\s*([-\deE.+]+)', stdout)
        if final_energy_match:
            metrics['final_energy'] = float(final_energy_match.group(1))

        drift_match = re.search(r'ENERGY_DRIFT:\s*([-\deE.+]+)', stdout)
        if drift_match:
            metrics['energy_drift'] = float(drift_match.group(1))
        
        return metrics
    
    def compute_statistics(self, metrics_list: List[Dict]) -> Dict:
        """Compute statistical summary from multiple runs"""
        successful_runs = [m for m in metrics_list if m.get('success', False)]
        
        if not successful_runs:
            return {'error': 'All runs failed', 'runs': len(metrics_list)}
        
        stats = {
            'runs': len(successful_runs),
            'total_runs': len(metrics_list),
            'success_rate': len(successful_runs) / len(metrics_list)
        }
        
        # Statistics for each metric
        tracked_metrics = [
            'simulation_time',
            'total_time',
            'wall_time',
            'initial_energy',
            'final_energy',
            'energy_drift'
        ]
        for metric in tracked_metrics:
            values = [m.get(metric) for m in successful_runs if metric in m]
            if values:
                stats[metric] = {
                    'mean': statistics.mean(values),
                    'median': statistics.median(values),
                    'stdev': statistics.stdev(values) if len(values) > 1 else 0,
                    'min': min(values),
                    'max': max(values),
                    'values': values
                }
        
        return stats
    
    def benchmark_phase(self, phase_name: str, configs: List[Dict], **kwargs) -> List[Dict]:
        """Run a benchmark phase with multiple configurations"""
        results = []
        
        print(f"\n{'='*80}")
        print(f"Phase: {phase_name}")
        print(f"{'='*80}\n")
        
        for i, config in enumerate(configs, 1):
            print(f"[{i}/{len(configs)}] Running: {config}")
            
            stats = self.run_simulation(**config, **kwargs)
            stats['config'] = config
            stats['phase'] = phase_name
            
            results.append(stats)
            
            if 'error' in stats:
                print(f"  ❌ Error: {stats['error']}")
            else:
                print(f"  ✅ Mean simulation time: {stats.get('simulation_time', {}).get('mean', 'N/A'):.6f}s")
                print(f"     Success rate: {stats['success_rate']*100:.1f}%")
        
        return results


def collect_metadata() -> Dict:
    """Collect system and build metadata"""
    metadata = {
        'timestamp': datetime.now().isoformat(),
        'system': {}
    }
    
    # CPU info
    try:
        if sys.platform == 'linux':
            with open('/proc/cpuinfo', 'r') as f:
                cpuinfo = f.read()
                model_match = re.search(r'model name\s*:\s*(.+)', cpuinfo)
                if model_match:
                    metadata['system']['cpu'] = model_match.group(1).strip()
        elif sys.platform == 'darwin':
            result = subprocess.run(['sysctl', '-n', 'machdep.cpu.brand_string'],
                                  capture_output=True, text=True)
            if result.returncode == 0:
                metadata['system']['cpu'] = result.stdout.strip()
    except:
        pass
    
    # Memory info
    try:
        if sys.platform == 'linux':
            with open('/proc/meminfo', 'r') as f:
                meminfo = f.read()
                mem_match = re.search(r'MemTotal:\s*(\d+)', meminfo)
                if mem_match:
                    metadata['system']['memory_gb'] = int(mem_match.group(1)) / 1024 / 1024
        elif sys.platform == 'darwin':
            result = subprocess.run(['sysctl', '-n', 'hw.memsize'],
                                  capture_output=True, text=True)
            if result.returncode == 0:
                metadata['system']['memory_gb'] = int(result.stdout.strip()) / 1024**3
    except:
        pass
    
    # Git info
    try:
        result = subprocess.run(['git', 'rev-parse', 'HEAD'],
                              capture_output=True, text=True)
        if result.returncode == 0:
            metadata['git']['commit'] = result.stdout.strip()
        
        result = subprocess.run(['git', 'branch', '--show-current'],
                              capture_output=True, text=True)
        if result.returncode == 0:
            metadata['git']['branch'] = result.stdout.strip()
    except:
        pass
    
    return metadata


def export_results(results: List[Dict], output_dir: Path, format: str = 'json'):
    """Export benchmark results to various formats"""
    output_dir.mkdir(parents=True, exist_ok=True)
    
    if format == 'json':
        output_file = output_dir / 'benchmark_results.json'
        with open(output_file, 'w') as f:
            json.dump(results, f, indent=2)
        print(f"\n✅ Results exported to: {output_file}")
    
    elif format == 'csv':
        import csv
        output_file = output_dir / 'benchmark_results.csv'
        # Flatten results for CSV
        rows = []
        for result in results:
            config = result.get('config', {})
            stats = result.get('simulation_time', {})
            row = {
                'phase': result.get('phase', ''),
                'bodies': config.get('bodies', ''),
                'nodes': config.get('nodes', ''),
                'threads': config.get('threads', ''),
                'theta': config.get('theta', ''),
                'mean': stats.get('mean', ''),
                'median': stats.get('median', ''),
                'stdev': stats.get('stdev', ''),
                'min': stats.get('min', ''),
                'max': stats.get('max', ''),
                'runs': result.get('runs', ''),
                'energy_drift_mean': result.get('energy_drift', {}).get('mean', ''),
                'energy_drift_stdev': result.get('energy_drift', {}).get('stdev', '')
            }
            rows.append(row)
        
        if rows:
            with open(output_file, 'w', newline='') as f:
                writer = csv.DictWriter(f, fieldnames=rows[0].keys())
                writer.writeheader()
                writer.writerows(rows)
            print(f"✅ Results exported to: {output_file}")


def main():
    parser = argparse.ArgumentParser(description='Enhanced benchmarking script')
    parser.add_argument('--binary', default='build/simulate',
                       help='Path to simulate binary')
    parser.add_argument('--runs', type=int, default=3,
                       help='Number of benchmark runs per configuration')
    parser.add_argument('--warmup', type=int, default=1,
                       help='Number of warmup runs')
    parser.add_argument('--output', default='benchmark/enhanced_results',
                       help='Output directory for results')
    parser.add_argument('--format', choices=['json', 'csv', 'both'], default='both',
                       help='Export format')
    
    args = parser.parse_args()
    
    # Collect metadata
    metadata = collect_metadata()
    
    # Initialize benchmark runner
    runner = BenchmarkRunner(args.binary, args.output, runs=args.runs, warmup=args.warmup)
    
    # Example benchmark configurations
    # In practice, load from config file
    bodies_configs = [
        {'bodies': 1000, 'nodes': 1, 'threads': 4, 'theta': 1.05},
        {'bodies': 5000, 'nodes': 1, 'threads': 4, 'theta': 1.05},
        {'bodies': 10000, 'nodes': 1, 'threads': 4, 'theta': 1.05},
    ]
    
    # Run benchmarks
    results = runner.benchmark_phase('bodies', bodies_configs)
    
    # Add metadata
    results_with_metadata = {
        'metadata': metadata,
        'results': results
    }
    
    # Export results
    output_dir = Path(args.output)
    if 'json' in args.format or args.format == 'both':
        export_results(results_with_metadata, output_dir, 'json')
    if 'csv' in args.format or args.format == 'both':
        export_results(results, output_dir, 'csv')
    
    print("\n✅ Benchmarking complete!")


if __name__ == '__main__':
    main()

