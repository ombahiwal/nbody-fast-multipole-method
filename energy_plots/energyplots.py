# energyplots.py: Stand-alone Python script for extracting and plotting energy vs. time
# Dependencies: pandas, matplotlib (install in a virtual environment)
#
# To create and activate a virtual environment:
#   python3 -m venv env
#   source env/bin/activate
#   pip install pandas matplotlib
#
# Usage: python energyplots.py <path_to_vs_outputs> <output_directory>

import sys
import os
import glob
import xml.etree.ElementTree as ET
import pandas as pd
import matplotlib.pyplot as plt


def parse_vtps(vs_dir):
    """
    Parse VTP files under vs_dir and return a DataFrame with columns [time, kinetic, potential, total].
    It searches recursively for all '*.vtp'.
    """
    vtp_paths = glob.glob(os.path.join(vs_dir, '**', '*.vtp'), recursive=True)
    if not vtp_paths:
        raise FileNotFoundError(f"No VTP files found under: {vs_dir}")

    records = []
    for vtp in sorted(vtp_paths, key=lambda p: os.path.getmtime(p)):
        # Attempt to parse timestep from directory structure
        parent = os.path.dirname(vtp)
        gp = os.path.dirname(parent)
        try:
            tstep = float(os.path.basename(gp))
        except ValueError:
            tstep = os.path.getmtime(vtp)

        tree = ET.parse(vtp)
        root = tree.getroot()
        ke = pe = te = None
        for da in root.findall('.//FieldData/DataArray'):
            name = da.get('Name', '').lower()
            if da.text and da.text.strip():
                try:
                    val = float(da.text.strip())
                except ValueError:
                    continue
            else:
                continue
            if 'kinetic' in name:
                ke = val
            elif 'potential' in name:
                pe = val
            elif 'total' in name:
                te = val
        if ke is None or pe is None or te is None:
            continue
        records.append({'time_s': tstep, 'kinetic_J': ke, 'potential_J': pe, 'total_J': te})

    if not records:
        raise ValueError(f"No valid energy data extracted from VTP files in: {vs_dir}")

    df = pd.DataFrame(records)
    df.sort_values('time_s', inplace=True)
    return df


def plot_energies(df, out_dir):
    """
    Generate combined and individual energy vs time plots in out_dir with units and high resolution.
    """
    os.makedirs(out_dir, exist_ok=True)
    # Save CSV
    csv_path = os.path.join(out_dir, 'energies.csv')
    df.to_csv(csv_path, index=False)

    # Combined plot
    fig, ax = plt.subplots(figsize=(10, 6), dpi=300)
    ax.plot(df['time_s'], df['kinetic_J'],   label='Kinetic Energy', linewidth=1)
    ax.plot(df['time_s'], df['potential_J'], label='Potential Energy', linewidth=1)
    ax.plot(df['time_s'], df['total_J'],     label='Total Energy', linewidth=1)
    ax.set_xlabel('Time (s)', fontsize=12)
    ax.set_ylabel('Energy (J)', fontsize=12)
    ax.set_title('Energy vs Time', fontsize=14)
    ax.legend(fontsize=10)
    ax.grid(True, linestyle='--', linewidth=0.5, alpha=0.7)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, 'energy_all.png'), dpi=300)
    plt.close(fig)

    # Separate plots for each component
    for comp in ['kinetic_J', 'potential_J', 'total_J']:
        label = comp.replace('_J', '').capitalize() + ' Energy'
        fig, ax = plt.subplots(figsize=(10, 6), dpi=300)
        ax.plot(df['time_s'], df[comp], linewidth=1)
        ax.set_xlabel('Time (s)', fontsize=12)
        ax.set_ylabel('Energy (J)', fontsize=12)
        ax.set_title(f'{label} vs Time', fontsize=14)
        ax.grid(True, linestyle='--', linewidth=0.5, alpha=0.7)
        fig.tight_layout()
        out_png = os.path.join(out_dir, f"{comp.replace('_J','')}_energy.png")
        fig.savefig(out_png, dpi=300)
        plt.close(fig)

    print(f"Plots saved in {out_dir}")


def main():
    if len(sys.argv) != 3:
        print("Usage: python energyplots.py <vs_outputs_dir> <output_plot_dir>")
        sys.exit(1)
    vs_dir = sys.argv[1]
    out_dir = sys.argv[2]
    if not os.path.isdir(vs_dir):
        print(f"Error: vs_outputs directory '{vs_dir}' not found.")
        sys.exit(1)
    try:
        df = parse_vtps(vs_dir)
    except Exception as e:
        print(f"Error parsing VTPs: {e}")
        sys.exit(1)
    plot_energies(df, out_dir)


if __name__ == '__main__':
    main()
