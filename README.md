# Fractional-SIR-Synchronization
MATLAB simulation codes for "The Synchronization Paradox in Network Epidemics Governed by Fractional Graph Diffusion". Implements fractional graph Laplacian diffusion, epidemic wave dynamics, and network synchronization.
# The Synchronization Paradox in Network Epidemics Governed by Fractional Graph Diffusion

This repository provides the official MATLAB implementation for the simulations and figures presented in:

> **The Synchronization Paradox in Network Epidemics Governed by Fractional Graph Diffusion**  
> *Sarihaa Sri, Madhab Barman, Manoj Kumar Yadav, and Nachiketa Mishra*

---

## File Description & Reproducibility

* **`Matrix_Heatmaps.m`** — Computes the classical and fractional Laplacian matrices and plots their sparsity heatmaps (**Figure 2**).
* **`Fractional_Homo_Hetero.m`** — Evaluates nodal infection dynamics, peak-delay windows ($\Delta T$), and wavefront inversion across the 8-node network (**Figure 3**).
* **`Asymptotic_Study.m`** — Simulates 50-node network consensus, phase loops, and theoretical exponential decay envelopes (**Figure 4**).
* **`Invasion_and_Ignition.m`** — Computes spatiotemporal invasion kinetics, empirical doubling time regressions, and the logarithmic ignition law (**Figure 5**).
* **`Consensus_Alignment_Study.m`** — Simulates state-space trajectory collapse and spatiotemporal wavefront heatmaps (**Figure 6**).
* **`model_new.m`** & **`model_new_hetero.m`** — Right-hand side ODE vector fields for homogeneous and heterogeneous fractional-diffusion SIR systems.

---

## How to Run
1. Open MATLAB and set this repository directory as your current folder.
2. Run any of the main analysis scripts (e.g., `Asymptotic_Study.m` or `Invasion_and_Ignition.m`).
3. Figures will be generated and displayed automatically.

---

## License
This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
