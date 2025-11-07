#!/usr/bin/env python3
"""
Compare Benchmark Results

Compare two benchmark runs and identify performance differences.
"""

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List
import statistics

def load_results(file_path: Path) -> Dict:
    """Load benchmark results from JSON file"""
    with open(file_path, 'r') as f:
        return json.load(f)

def compare_results(baseline: Dict, current: Dict, threshold: float = 0.05) -> Dict:
    """Compare two benchmark result sets"""
    comparison = {
        'baseline': str(baseline.get('metadata', {}).get('timestamp', 'unknown')),
        'current': str(current.get('metadata', {}).get('timestamp', 'unknown')),
        'comparisons': []
    }
    
    baseline_results = {r.get('config', {}): r for r in baseline.get('results', [])}
    current_results = {r.get('config', {}): r for r in current.get('results', [])}
    
    # Find matching configurations
    for config_key in set(baseline_results.keys()) & set(current_results.keys()):
        baseline_result = baseline_results[config_key]
        current_result = current_results[config_key]
        
        baseline_time = baseline_result.get('simulation_time', {}).get('mean', 0)
        current_time = current_result.get('simulation_time', {}).get('mean', 0)
        
        if baseline_time > 0:
            speedup = baseline_time / current_time if current_time > 0 else 0
            improvement = (baseline_time - current_time) / baseline_time * 100
            
            is_regression = improvement < -threshold * 100
            
            comparison['comparisons'].append({
                'config': baseline_result.get('config', {}),
                'baseline_time': baseline_time,
                'current_time': current_time,
                'speedup': speedup,
                'improvement_percent': improvement,
                'is_regression': is_regression
            })
    
    return comparison

def print_comparison(comparison: Dict):
    """Print comparison results in human-readable format"""
    print("="*80)
    print("Benchmark Comparison")
    print("="*80)
    print(f"Baseline: {comparison['baseline']}")
    print(f"Current:  {comparison['current']}")
    print()
    
    for comp in comparison['comparisons']:
        config = comp['config']
        print(f"Config: bodies={config.get('bodies')}, nodes={config.get('nodes')}, "
              f"threads={config.get('threads')}, theta={config.get('theta')}")
        print(f"  Baseline: {comp['baseline_time']:.6f}s")
        print(f"  Current:  {comp['current_time']:.6f}s")
        print(f"  Speedup:  {comp['speedup']:.2f}x")
        print(f"  Change:   {comp['improvement_percent']:+.1f}%", end='')
        
        if comp['is_regression']:
            print(" ⚠️  REGRESSION")
        elif comp['improvement_percent'] > 0:
            print(" ✅ IMPROVEMENT")
        else:
            print(" ➡️  NO CHANGE")
        print()

def main():
    parser = argparse.ArgumentParser(description='Compare benchmark results')
    parser.add_argument('baseline', type=Path, help='Baseline benchmark JSON file')
    parser.add_argument('current', type=Path, help='Current benchmark JSON file')
    parser.add_argument('--threshold', type=float, default=0.05,
                       help='Regression threshold (default: 5%%)')
    parser.add_argument('--output', type=Path, help='Output comparison JSON file')
    
    args = parser.parse_args()
    
    # Load results
    baseline = load_results(args.baseline)
    current = load_results(args.current)
    
    # Compare
    comparison = compare_results(baseline, current, args.threshold)
    
    # Print
    print_comparison(comparison)
    
    # Export if requested
    if args.output:
        with open(args.output, 'w') as f:
            json.dump(comparison, f, indent=2)
        print(f"✅ Comparison exported to: {args.output}")
    
    # Exit with error if regression detected
    regressions = [c for c in comparison['comparisons'] if c['is_regression']]
    if regressions:
        print(f"⚠️  {len(regressions)} regression(s) detected!")
        sys.exit(1)
    else:
        print("✅ No regressions detected")
        sys.exit(0)

if __name__ == '__main__':
    main()

