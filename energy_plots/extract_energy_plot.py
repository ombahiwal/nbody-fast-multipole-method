#!/usr/bin/env python3
"""
Extract energy data from ParaView VTP files and create plots.

This script reads a PVD file, extracts energy values from all VTP files,
and creates a matplotlib plot showing kinetic, potential, and total energy over time.

Usage:
    python extract_energy_plot.py <pvd_file> [output_image]

Example:
    python extract_energy_plot.py build/sim_s1/sim_scenario1_dt1h_tend12y_vs2d_bodies19054.pvd energy_plot.png
"""

import sys
import xml.etree.ElementTree as ET
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

def extract_energy_from_vtp(vtp_file):
    """Extract energy values from a single VTP file."""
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
                except ValueError:
                    pass
        
        kinetic = energies.get('kinetic energy', None)
        potential = energies.get('potential energy', None)
        total = energies.get('total energy', None)
        virial = energies.get('virial equilibrium', None)
        
        return kinetic, potential, total, virial
    except Exception as e:
        print(f"Error reading {vtp_file}: {e}")
        return None, None, None, None

def extract_energies_from_pvd(pvd_file):
    """Extract energy data from all timesteps in a PVD file."""
    try:
        tree = ET.parse(pvd_file)
        root = tree.getroot()
        
        pvd_dir = Path(pvd_file).parent
        times = []
        kinetic = []
        potential = []
        total = []
        
        # Find all DataSet elements
        collection = root.find('.//Collection')
        if collection is None:
            print("Error: No Collection found in PVD file")
            return None, None, None, None
        
        # Sort by timestep
        datasets = []
        for data_set in collection.findall('DataSet'):
            timestep = float(data_set.get('timestep', 0))
            file_path = data_set.get('file', '')
            datasets.append((timestep, file_path))
        
        datasets.sort(key=lambda x: x[0])  # Sort by timestep
        
        for timestep, file_path in datasets:
            # Construct full path
            if not Path(file_path).is_absolute():
                vtp_path = pvd_dir / file_path
            else:
                vtp_path = Path(file_path)
            
            if vtp_path.exists():
                ke, pe, te, _ = extract_energy_from_vtp(vtp_path)
                if ke is not None:
                    times.append(timestep)
                    kinetic.append(ke)
                    potential.append(pe)
                    total.append(te)
            else:
                print(f"Warning: VTP file not found: {vtp_path}")
        
        if len(times) == 0:
            return None, None, None, None
        
        return np.array(times), np.array(kinetic), np.array(potential), np.array(total)
    except Exception as e:
        print(f"Error reading PVD file: {e}")
        return None, None, None, None

def create_energy_plot(times, kinetic, potential, total, output_file):
    """Create energy plot and save to file."""
    fig, ax = plt.subplots(figsize=(12, 7))
    
    # Plot energy curves
    ax.plot(times, kinetic, label='Kinetic Energy', color='#2E86AB', linewidth=2.5, alpha=0.8)
    ax.plot(times, potential, label='Potential Energy', color='#F24236', linewidth=2.5, alpha=0.8)
    ax.plot(times, total, label='Total Energy', color='#06A77D', linewidth=2.5, linestyle='--', alpha=0.9)
    
    # Highlight last point
    if len(times) > 0:
        ax.plot(times[-1], kinetic[-1], 'o', color='#2E86AB', markersize=10, label='Last KE')
        ax.plot(times[-1], potential[-1], 'o', color='#F24236', markersize=10, label='Last PE')
        ax.plot(times[-1], total[-1], 'o', color='#06A77D', markersize=10, label='Last Total')
        ax.axvline(times[-1], color='red', linestyle=':', alpha=0.5, linewidth=2, label='Last Timestep')
    
    # Formatting
    ax.set_xlabel('Time (days)', fontsize=14, fontweight='bold')
    ax.set_ylabel('Energy (J)', fontsize=14, fontweight='bold')
    ax.set_title('Energy Conservation Over Time', fontsize=16, fontweight='bold', pad=20)
    ax.legend(loc='best', fontsize=11, framealpha=0.9)
    ax.grid(True, alpha=0.3, linestyle='--')
    
    # Format y-axis to scientific notation if needed
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # Add statistics text box
    if len(times) > 0:
        energy_conservation = abs((total[-1] - total[0]) / total[0]) * 100 if total[0] != 0 else 0
        stats_text = f'Energy Conservation: {energy_conservation:.6f}% drift\n'
        stats_text += f'Initial Total: {total[0]:.6e} J\n'
        stats_text += f'Final Total: {total[-1]:.6e} J'
        ax.text(0.02, 0.98, stats_text, transform=ax.transAxes,
                fontsize=10, verticalalignment='top',
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f" Energy plot saved to: {output_file}")

def main():
    if len(sys.argv) < 2:
        print("Usage: python extract_energy_plot.py <pvd_file> [output_image]")
        print("\nExample:")
        print("  python extract_energy_plot.py build/sim_s1/sim_scenario1_dt1h_tend12y_vs2d_bodies19054.pvd energy_plot.png")
        sys.exit(1)
    
    pvd_file = sys.argv[1]
    output_file = sys.argv[2] if len(sys.argv) > 2 else 'energy_plot.png'
    
    if not Path(pvd_file).exists():
        print(f"Error: PVD file not found: {pvd_file}")
        sys.exit(1)
    
    print(f"Extracting energy data from: {pvd_file}")
    times, kinetic, potential, total = extract_energies_from_pvd(pvd_file)
    
    if times is not None and len(times) > 0:
        print(f" Extracted {len(times)} timesteps")
        print(f"   Time range: {times[0]:.2f} to {times[-1]:.2f} days")
        print(f"   Kinetic energy range: {np.min(kinetic):.6e} to {np.max(kinetic):.6e} J")
        print(f"   Potential energy range: {np.min(potential):.6e} to {np.max(potential):.6e} J")
        print(f"   Total energy range: {np.min(total):.6e} to {np.max(total):.6e} J")
        create_energy_plot(times, kinetic, potential, total, output_file)
    else:
        print(" Error: No energy data extracted")
        print("   Make sure the PVD file references valid VTP files")
        sys.exit(1)

if __name__ == '__main__':
    main()

