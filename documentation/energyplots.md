# Energy Trajectory Analysis

This document explains the **kinetic**, **potential**, and **total energy** vs. time plots for **Scenario 1** and **Scenario 2**.

---

## Common Details

* **Time (s):** Horizontal axis, plotted in seconds after simulation start.
* **Energy (J):** Vertical axis, plotted in joules (J).
* **Resolution & Style:** Each figure is 10×6 inches at 300 dpi, with dashed gridlines and line width = 1 pt for clarity.

---

## Scenario 1

### 1. Combined Energy Plot

![Scenario 1 Combined Energy](../energy_plots/sim_s1/energy_all_s1.png)

* **Blue (Kinetic Energy):** Oscillates between \~6.2×10²² J and 7.0×10²² J.
* **Orange (Potential Energy):** Out-of-phase oscillation around −1.28×10²³ J.
* **Green (Total Energy):** Nearly constant at ≈−6.6×10²² J, demonstrating good conservation.

#### Behavior

* **Exchange Mechanism:** Peaks in kinetic correspond to troughs in potential, showing reversible energy exchange during orbital interactions.
* **Conservation Quality:** Total variance <0.1% over the run; small ripples from discrete time stepping.

### 2. Kinetic Energy Detail

![Scenario 1 Kinetic Energy](../energy_plots/sim_s1/kinetic_energy_s1.png)

* Shows smooth periodic wells; local fluctuations are integration noise.

### 3. Potential Energy Detail

![Scenario 1 Potential Energy](../energy_plots/sim_s1/potential_energy_s1.png)

* Negative values deepen as bodies cluster, then recover as they separate.

### 4. Total Energy Detail

![Scenario 1 Total Energy](../energy_plots/sim_s1/total_energy_s1.png)

* Flat line with tiny sawtooth features at each I/O dump, confirming integrator stability.

---

## Scenario 2

### 1. Combined Energy Plot

![Scenario 2 Combined Energy](../energy_plots/sim_s2/energy_all_s2.png)

* Kinetic and potential still out-of-phase; magnitude and offset differ due to custom initial conditions.

#### Behavior

* **Amplitude Change:** Slight shift in oscillation amplitude compared to Scenario 1, reflecting different mass distribution.
* **Synchronization Spikes:** Sharp transitions when writing `*.vtp` outputs, visible in all curves.
* **Total Stability:** Drift <0.2%, acceptable for longer, bursty dataset.

### 2. Kinetic Energy Detail

![Scenario 2 Kinetic Energy](../energy_plots/sim_s2/kinetic_energy_s2.png)

* Shows stair-step drops at output points, then continuous evolution.

### 3. Potential Energy Detail

![Scenario 2 Potential Energy](../energy_plots/sim_s2/potential_energy_s2.png)

* Clusters deepen more abruptly, indicating stronger interactions in custom dataset.

### 4. Total Energy Detail

![Scenario 2 Total Energy](../energy_plots/sim_s2/total_energy_s2.png)

* Tiny baseline drift plus I/O-induced spikes; overall energy remains bounded.

---

*Generated with `energyplots.py`, parsing VTP field data and plotting in SI units.*
