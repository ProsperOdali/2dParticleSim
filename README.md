# 2D Particle Simulation

A Python implementation of a two-dimensional gas particle simulation demonstrating the emergence of the Maxwell–Boltzmann speed distribution from microscopic elastic collisions.

## Overview

This project simulates the motion of **10,000 particles** confined within a square container. Particles undergo elastic collisions with one another and with the walls of the container. As the simulation evolves, the initially non-equilibrium velocity distribution gradually approaches the theoretical Maxwell–Boltzmann distribution predicted by statistical mechanics.

The project combines numerical simulation with data analysis to investigate how macroscopic thermodynamic behaviour emerges from simple microscopic interactions.

## Features

* Simulation of 10,000 particles in a 2D box
* Elastic particle–particle and particle–wall collisions
* Spatial grid partitioning to accelerate collision detection
* Recording of particle positions and velocities throughout the simulation
* Analysis of total kinetic energy
* Estimation of equilibrium temperature from particle velocities
* Comparison of the simulated speed distribution with the theoretical Maxwell–Boltzmann distribution

## Repository Structure

```text
2dParticleSim/
│
├── simulation.py          # Main simulation
├── analysis.ipynb         # Data analysis and visualisation
├── simulation_data.csv    # Example simulation output (if included)
├── requirements.txt
└── README.md
```

*(File names may differ depending on the repository version.)*

## Physics

The simulation assumes:

* Two-dimensional square container (1000 × 1000)
* 10,000 particles
* Particle mass of 50 kg
* Perfectly elastic collisions
* Fixed timestep of 0.1 s
* Total simulated physical time of 300 s

At equilibrium, the simulated speed distribution is compared with the theoretical Maxwell–Boltzmann distribution for a two-dimensional gas.

## Results

The accompanying Jupyter notebook demonstrates:

* Evolution of the particle speed distribution
* Total kinetic energy as a function of time
* Estimation of the system temperature
* Comparison between simulated and theoretical speed distributions

Although the simulation reproduces the expected qualitative behaviour, a gradual loss of total kinetic energy is observed over time, indicating numerical inaccuracies in the current collision implementation.

## Current Limitations

The present implementation uses centre-based spatial partitioning for collision detection. As a result, collisions between particles located in neighbouring grid cells may be missed, reducing physical accuracy and contributing to numerical error.

These limitations do not prevent the emergence of the Maxwell–Boltzmann distribution but provide opportunities for further refinement.

## Future Work

Planned improvements include:

* Implement neighbouring-cell collision detection
* Improve conservation of kinetic energy
* Quantitatively compare simulated and theoretical distributions using statistical goodness-of-fit measures
* Investigate the effects of timestep size on simulation accuracy
* Further optimise performance for larger systems

## Requirements

* Python 3.x
* NumPy
* Pandas
* Matplotlib
* SciPy
* Jupyter Notebook

Install dependencies with

```bash
pip install -r requirements.txt
```

## Running the Simulation

```bash
python simulation.py
```

After generating the simulation data, open the analysis notebook to reproduce the figures and statistical analysis.

## License

This project is released under the MIT License.