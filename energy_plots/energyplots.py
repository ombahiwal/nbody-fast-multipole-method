#!/usr/bin/env python3
"""
Enhanced Energy Plotting Script for N-Body Simulation

Extracts energy data from VTP files (via PVD file) and creates comprehensive
energy plots with analysis.

Features:
- Reads from PVD file for accurate timestep information
- Handles multiple MPI ranks correctly
- Energy conservation analysis
- High-quality plots with proper units
- Multiple output formats

Dependencies: pandas, matplotlib, numpy
  Install: pip install pandas matplotlib numpy

Usage:
    python energyplots.py <pvd_file> <output_directory> [--format png|pdf|svg]

Example:
    python energyplots.py build/sim_s1/sim_scenario1_dt1h_tend12y_vs2d_bodies19054.pvd energy_plots/
"""

import sys
import os
import argparse
import xml.etree.ElementTree as ET
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

# Set matplotlib style for better plots
try:
    plt.style.use('seaborn-v0_8-darkgrid')
except OSError:
    try:
        plt.style.use('seaborn-darkgrid')
    except OSError:
        plt.style.use('default')

def extract_energy_from_vtp(vtp_file):
    """
    Extract energy values from a single VTP file.
    
    Returns: (kinetic, potential, total, virial) or (None, None, None, None) if error
    """
    try:
        tree = ET.parse(vtp_file)
        root = tree.getroot()
        
        # Find FieldData
        field_data = root.find('.//FieldData')
        if field_data is None:
            return None, None, None, None
        
        # Extract energy values
        energies = {}
        for data_array in field_data.findall('DataArray'):
            name = data_array.get('Name', '').lower()
            value_text = data_array.text.strip() if data_array.text else ''
            if value_text:
                try:
                    energies[name] = float(value_text)
                except (ValueError, AttributeError):
                    continue
        
        kinetic = energies.get('kinetic energy', None)
        potential = energies.get('potential energy', None)
        total = energies.get('total energy', None)
        virial = energies.get('virial equilibrium', None)
        
        return kinetic, potential, total, virial
    except Exception as e:
        print(f"Warning: Error reading {vtp_file}: {e}", file=sys.stderr)
        return None, None, None, None

def parse_pvd_file(pvd_file):
    """
    Parse PVD file and extract energy data from all referenced VTP files.
    
    Returns: DataFrame with columns [time_days, kinetic_J, potential_J, total_J, virial]
    """
    pvd_path = Path(pvd_file)
    if not pvd_path.exists():
        raise FileNotFoundError(f"PVD file not found: {pvd_file}")
    
    pvd_dir = pvd_path.parent
    
    # Parse PVD file
    tree = ET.parse(pvd_file)
    root = tree.getroot()
    
    collection = root.find('.//Collection')
    if collection is None:
        raise ValueError("No Collection element found in PVD file")
    
    # Collect all datasets with their timesteps
    datasets = []
    for data_set in collection.findall('DataSet'):
        timestep_str = data_set.get('timestep', '0')
        file_path = data_set.get('file', '')
        
        try:
            timestep = float(timestep_str)
        except ValueError:
            print(f"Warning: Invalid timestep '{timestep_str}', skipping", file=sys.stderr)
            continue
        
        # Construct full path to VTP file
        if not Path(file_path).is_absolute():
            vtp_path = pvd_dir / file_path
        else:
            vtp_path = Path(file_path)
        
        datasets.append((timestep, vtp_path))
    
    if not datasets:
        raise ValueError("No valid datasets found in PVD file")
    
    # Sort by timestep
    datasets.sort(key=lambda x: x[0])
    
    # Extract energy from each VTP file
    records = []
    for timestep, vtp_path in datasets:
        if not vtp_path.exists():
            print(f"Warning: VTP file not found: {vtp_path}", file=sys.stderr)
            continue
        
        ke, pe, te, virial = extract_energy_from_vtp(vtp_path)
        if ke is not None and pe is not None and te is not None:
            records.append({
                'time_days': timestep,
                'kinetic_J': ke,
                'potential_J': pe,
                'total_J': te,
                'virial': virial if virial is not None else np.nan
            })
        else:
            print(f"Warning: Incomplete energy data in {vtp_path}", file=sys.stderr)
    
    if not records:
        raise ValueError("No valid energy data extracted from VTP files")
    
    df = pd.DataFrame(records)
    df.sort_values('time_days', inplace=True)
    df.reset_index(drop=True, inplace=True)
    
    return df

def calculate_energy_statistics(df):
    """Calculate energy conservation statistics."""
    if len(df) < 2:
        return {}
    
    initial_total = df['total_J'].iloc[0]
    final_total = df['total_J'].iloc[-1]
    
    # Energy drift
    if initial_total != 0:
        energy_drift_percent = abs((final_total - initial_total) / initial_total) * 100
        energy_drift_absolute = abs(final_total - initial_total)
    else:
        energy_drift_percent = np.nan
        energy_drift_absolute = np.nan
    
    # Energy variation (standard deviation)
    energy_std = df['total_J'].std()
    energy_mean = df['total_J'].mean()
    energy_cv = (energy_std / abs(energy_mean) * 100) if energy_mean != 0 else np.nan
    
    # Kinetic and potential energy ranges
    ke_range = df['kinetic_J'].max() - df['kinetic_J'].min()
    pe_range = df['potential_J'].max() - df['potential_J'].min()
    
    return {
        'initial_total_J': initial_total,
        'final_total_J': final_total,
        'energy_drift_percent': energy_drift_percent,
        'energy_drift_absolute_J': energy_drift_absolute,
        'energy_std_J': energy_std,
        'energy_cv_percent': energy_cv,
        'kinetic_range_J': ke_range,
        'potential_range_J': pe_range,
        'num_timesteps': len(df)
    }

def plot_combined_energies(df, output_path, file_format='png', stats=None):
    """
    Create combined energy plot with all three energy types.
    
    Args:
        df: DataFrame with energy data
        output_path: Path to save plot (without extension)
        file_format: 'png', 'pdf', or 'svg'
        stats: Dictionary with energy statistics (optional)
    """
    fig, ax = plt.subplots(figsize=(12, 7))
    
    # Plot energy curves
    ax.plot(df['time_days'], df['kinetic_J'], 
            label='Kinetic Energy', 
            color='#2E86AB', 
            linewidth=2.5, 
            alpha=0.85)
    
    ax.plot(df['time_days'], df['potential_J'], 
            label='Potential Energy', 
            color='#F24236', 
            linewidth=2.5, 
            alpha=0.85)
    
    ax.plot(df['time_days'], df['total_J'], 
            label='Total Energy', 
            color='#06A77D', 
            linewidth=2.5, 
            linestyle='--', 
            alpha=0.9)
    
    # Highlight first and last points
    if len(df) > 0:
        ax.plot(df['time_days'].iloc[0], df['kinetic_J'].iloc[0], 
                'o', color='#2E86AB', markersize=8, zorder=5)
        ax.plot(df['time_days'].iloc[0], df['potential_J'].iloc[0], 
                'o', color='#F24236', markersize=8, zorder=5)
        ax.plot(df['time_days'].iloc[0], df['total_J'].iloc[0], 
                'o', color='#06A77D', markersize=8, zorder=5)
        
        ax.plot(df['time_days'].iloc[-1], df['kinetic_J'].iloc[-1], 
                's', color='#2E86AB', markersize=10, zorder=5, label='Last KE')
        ax.plot(df['time_days'].iloc[-1], df['potential_J'].iloc[-1], 
                's', color='#F24236', markersize=10, zorder=5, label='Last PE')
        ax.plot(df['time_days'].iloc[-1], df['total_J'].iloc[-1], 
                's', color='#06A77D', markersize=10, zorder=5, label='Last Total')
        
        # Vertical line at last timestep
        ax.axvline(df['time_days'].iloc[-1], 
                   color='red', 
                   linestyle=':', 
                   alpha=0.5, 
                   linewidth=2, 
                   label='Last Timestep')
    
    # Formatting
    ax.set_xlabel('Time (days)', fontsize=14, fontweight='bold')
    ax.set_ylabel('Energy (J)', fontsize=14, fontweight='bold')
    ax.set_title('Energy Conservation Over Time', fontsize=16, fontweight='bold', pad=20)
    ax.legend(loc='best', fontsize=11, framealpha=0.9, ncol=2)
    ax.grid(True, alpha=0.3, linestyle='--')
    
    # Format y-axis to scientific notation
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0, 0))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, p: f'{x:.2e}'))
    
    # Add statistics text box
    if stats:
        stats_text = f'Energy Conservation Analysis\n'
        stats_text += f'Initial Total: {stats["initial_total_J"]:.6e} J\n'
        stats_text += f'Final Total: {stats["final_total_J"]:.6e} J\n'
        if not np.isnan(stats['energy_drift_percent']):
            stats_text += f'Energy Drift: {stats["energy_drift_percent"]:.6f}%\n'
            stats_text += f'Absolute Drift: {stats["energy_drift_absolute_J"]:.6e} J\n'
        stats_text += f'Coefficient of Variation: {stats["energy_cv_percent"]:.4f}%\n'
        stats_text += f'Timesteps: {stats["num_timesteps"]}'
        
        ax.text(0.02, 0.98, stats_text, transform=ax.transAxes,
                fontsize=10, verticalalignment='top',
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8),
                family='monospace')
    
    plt.tight_layout()
    
    # Save in requested format
    output_file = f"{output_path}_all.{file_format}"
    plt.savefig(output_file, dpi=300, bbox_inches='tight', format=file_format)
    plt.close(fig)
    
    print(f"✅ Combined plot saved: {output_file}")

def plot_individual_energies(df, output_dir, file_format='png'):
    """
    Create individual plots for each energy type.
    
    Args:
        df: DataFrame with energy data
        output_dir: Directory to save plots
        file_format: 'png', 'pdf', or 'svg'
    """
    colors = {
        'kinetic_J': '#2E86AB',
        'potential_J': '#F24236',
        'total_J': '#06A77D'
    }
    
    labels = {
        'kinetic_J': 'Kinetic Energy',
        'potential_J': 'Potential Energy',
        'total_J': 'Total Energy'
    }
    
    for comp in ['kinetic_J', 'potential_J', 'total_J']:
        fig, ax = plt.subplots(figsize=(10, 6))
        
        ax.plot(df['time_days'], df[comp], 
                color=colors[comp], 
                linewidth=2.5, 
                alpha=0.85)
        
        # Highlight first and last points
        ax.plot(df['time_days'].iloc[0], df[comp].iloc[0], 
                'o', color=colors[comp], markersize=8, zorder=5)
        ax.plot(df['time_days'].iloc[-1], df[comp].iloc[-1], 
                's', color=colors[comp], markersize=10, zorder=5)
        
        ax.set_xlabel('Time (days)', fontsize=12, fontweight='bold')
        ax.set_ylabel('Energy (J)', fontsize=12, fontweight='bold')
        ax.set_title(f'{labels[comp]} vs. Time', fontsize=14, fontweight='bold')
        ax.grid(True, alpha=0.3, linestyle='--')
        
        # Format y-axis
        ax.ticklabel_format(style='scientific', axis='y', scilimits=(0, 0))
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, p: f'{x:.2e}'))
        
        plt.tight_layout()
        
        comp_name = comp.replace('_J', '')
        output_file = os.path.join(output_dir, f'{comp_name}_energy.{file_format}')
        plt.savefig(output_file, dpi=300, bbox_inches='tight', format=file_format)
        plt.close(fig)
        
        print(f"✅ Individual plot saved: {output_file}")

def plot_energy_conservation(df, output_path, file_format='png', stats=None):
    """
    Create a focused plot showing energy conservation (total energy only).
    
    Args:
        df: DataFrame with energy data
        output_path: Path to save plot (without extension)
        file_format: 'png', 'pdf', or 'svg'
        stats: Dictionary with energy statistics (optional)
    """
    fig, ax = plt.subplots(figsize=(12, 6))
    
    # Plot total energy
    ax.plot(df['time_days'], df['total_J'], 
            color='#06A77D', 
            linewidth=2.5, 
            label='Total Energy')
    
    # Add horizontal line at initial value for reference
    if len(df) > 0:
        initial_energy = df['total_J'].iloc[0]
        ax.axhline(initial_energy, 
                   color='red', 
                   linestyle='--', 
                   alpha=0.5, 
                   linewidth=2, 
                   label=f'Initial Energy: {initial_energy:.6e} J')
    
    # Highlight first and last points
    ax.plot(df['time_days'].iloc[0], df['total_J'].iloc[0], 
            'o', color='#06A77D', markersize=10, zorder=5, label='Start')
    ax.plot(df['time_days'].iloc[-1], df['total_J'].iloc[-1], 
            's', color='#06A77D', markersize=12, zorder=5, label='End')
    
    ax.set_xlabel('Time (days)', fontsize=14, fontweight='bold')
    ax.set_ylabel('Total Energy (J)', fontsize=14, fontweight='bold')
    ax.set_title('Energy Conservation (Total Energy)', fontsize=16, fontweight='bold', pad=20)
    ax.legend(loc='best', fontsize=11, framealpha=0.9)
    ax.grid(True, alpha=0.3, linestyle='--')
    
    # Format y-axis
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0, 0))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, p: f'{x:.2e}'))
    
    # Add zoomed inset if energy drift is small
    if stats and not np.isnan(stats['energy_drift_percent']) and stats['energy_drift_percent'] < 1.0:
        try:
            from mpl_toolkits.axes_grid1.inset_locator import inset_axes
            axins = inset_axes(ax, width="40%", height="30%", loc='upper right')
            axins.plot(df['time_days'], df['total_J'], color='#06A77D', linewidth=1.5)
            axins.axhline(initial_energy, color='red', linestyle='--', alpha=0.5, linewidth=1)
            axins.set_title('Zoomed View', fontsize=9)
            axins.ticklabel_format(style='scientific', axis='y', scilimits=(0, 0))
            axins.grid(True, alpha=0.3)
        except ImportError:
            pass  # Skip inset if not available
    
    plt.tight_layout()
    
    output_file = f"{output_path}_conservation.{file_format}"
    plt.savefig(output_file, dpi=300, bbox_inches='tight', format=file_format)
    plt.close(fig)
    
    print(f"✅ Conservation plot saved: {output_file}")

def main():
    parser = argparse.ArgumentParser(
        description='Extract and plot energy data from N-body simulation VTP files',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python energyplots.py build/sim_s1/sim_scenario1_*.pvd energy_plots/
  python energyplots.py build/sim_s1/sim_scenario1_*.pvd energy_plots/ --format pdf
        """
    )
    
    parser.add_argument('pvd_file', 
                       help='Path to PVD file (e.g., sim_scenario1_*.pvd)')
    parser.add_argument('output_dir', 
                       help='Output directory for plots and CSV')
    parser.add_argument('--format', 
                       choices=['png', 'pdf', 'svg'], 
                       default='png',
                       help='Output format for plots (default: png)')
    
    args = parser.parse_args()
    
    # Validate inputs
    pvd_path = Path(args.pvd_file)
    if not pvd_path.exists():
        print(f"❌ Error: PVD file not found: {args.pvd_file}", file=sys.stderr)
        sys.exit(1)
    
    # Create output directory
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"📊 Extracting energy data from: {args.pvd_file}")
    print(f"📁 Output directory: {args.output_dir}")
    print()
    
    try:
        # Parse PVD file and extract energies
        df = parse_pvd_file(args.pvd_file)
        print(f"✅ Extracted {len(df)} timesteps")
        print(f"   Time range: {df['time_days'].min():.2f} to {df['time_days'].max():.2f} days")
        print()
        
        # Calculate statistics
        stats = calculate_energy_statistics(df)
        print("📈 Energy Statistics:")
        print(f"   Initial Total Energy: {stats['initial_total_J']:.6e} J")
        print(f"   Final Total Energy: {stats['final_total_J']:.6e} J")
        if not np.isnan(stats['energy_drift_percent']):
            print(f"   Energy Drift: {stats['energy_drift_percent']:.6f}%")
            print(f"   Absolute Drift: {stats['energy_drift_absolute_J']:.6e} J")
        print(f"   Coefficient of Variation: {stats['energy_cv_percent']:.4f}%")
        print()
        
        # Save CSV
        csv_path = output_dir / 'energies.csv'
        df.to_csv(csv_path, index=False)
        print(f"✅ Energy data saved to CSV: {csv_path}")
        print()
        
        # Generate plots
        output_base = str(output_dir / 'energy')
        
        print("📊 Generating plots...")
        plot_combined_energies(df, output_base, args.format, stats)
        plot_individual_energies(df, str(output_dir), args.format)
        plot_energy_conservation(df, output_base, args.format, stats)
        
        print()
        print("✅ All plots generated successfully!")
        print(f"   Output directory: {output_dir}")
        
    except Exception as e:
        print(f"❌ Error: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(1)

if __name__ == '__main__':
    main()

