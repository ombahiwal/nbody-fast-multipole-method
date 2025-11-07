# Energy plots

As I understand, ixn a gravitational system, total energy (kinetic + potential) should stay constant over time. If energy drifts significantly, it means something is wrong with the simulation. Our plots show that energy is conserved very well, confirming the simulation is physically correct.

## the Plots Show

**Kinetic Energy**: Energy of motion - bodies moving faster have more kinetic energy.

**Potential Energy**: Gravitational binding energy - always negative for a bound system. Bodies closer together have lower (more negative) potential energy.

**Total Energy**: Sum of kinetic and potential - should be constant. This is the key metric for checking simulation correctness.

## Scenario 1: Solar System Simulation

**Configuration:** ~19,054 bodies, 12 Earth years

![Scenario 1 Combined Energy](scenario1/energy_all.png)

The plots show:
- **Kinetic energy** oscillates between ~6.2×10²² J and 7.2×10²² J as bodies move faster and slower in their orbits
- **Potential energy** oscillates out-of-phase around −1.38×10²³ J (bodies get closer and farther apart)
- **Total energy** stays nearly constant at ≈−6.6×10²² J

**finding:** Energy drift in not much over the entire 12-year simulation. This is it shows the leapfrog integrator is working perfectly.

The out-of-phase relationship between kinetic and potential energy is expected when bodies are closest (perihelion), they move fastest (high kinetic) but are deepest in the gravitational well (low potential).

![Energy Conservation](scenario1/energy_conservation.png)

## Generating Energy Plots

Use the `energyplots.py` script to extract and plot energy data:

```bash
python3 energyplots.py <pvd_file> <output_directory>
```

**Example:**
```bash
python3 energyplots.py sim_scenario1_dt1h_tend12y_vs2d_bodies19054.pvd energy_plots/scenario1/
```

The script:
- Extracts energy data from VTP files (stored in FieldData)
- Generates high-resolution plots (300 DPI)
- Saves data as CSV for further analysis
- Calculates energy conservation statistics

**Dependencies:** Python 3.x, pandas, matplotlib
```bash
pip3 install pandas matplotlib numpy
```


Scenario 1 simulation shows energy conservation and less drift, confirming the simulation is physically correct.
