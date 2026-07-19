# 2D Particle Simulation

A Python implementation of a two-dimensional molecular dynamics simulation investigating the emergence of the Maxwell–Boltzmann speed distribution from microscopic elastic collisions.

---

## Overview

This project simulates the motion of identical particles confined within a two-dimensional square container. The particles undergo perfectly elastic collisions with one another and with the container walls while moving according to Newtonian mechanics.

Starting from an arbitrary initial velocity distribution, the system evolves toward thermodynamic equilibrium, allowing the simulated speed distribution to be compared with the theoretical Maxwell–Boltzmann distribution.

The project was developed as an exploration of computational physics, numerical simulation, and algorithm design rather than as a production molecular dynamics package.

---

## Features

- Two-dimensional particle simulation
- Elastic particle-particle collisions
- Elastic wall collisions
- Uniform spatial grid for collision detection
- Neighbour-cell searching to detect collisions across cell boundaries
- Automatic resizing of the simulation domain to maintain approximately constant particle density
- Multiprocessing support for running multiple simulations simultaneously
- Data collection for statistical analysis
- Jupyter notebook for analysing simulation results

---

## Repository Structure

```text
2dParticleSim/
│
├── sim.py                 # Main simulation
├── utils.py               # Particle class and helper functions
├── analysis.ipynb         # Statistical analysis
├── requirements.txt
└── README.md
```

---

## Physics

The simulation assumes

- identical particles
- equal masses
- perfectly elastic collisions
- rigid reflecting walls
- fixed timestep integration
- constant particle density

The simulation domain is chosen automatically using

$$
L=   \left \lfloor \sqrt{\frac{N\pi}{\phi}} \right \rfloor,
$$

where

$N$ is the number of particles

$\phi$ is the packing factor.

Keeping the density approximately constant allows collision detection to remain efficient as the number of particles increases.

---

## Collision Detection

A straightforward implementation compares every particle with every other particle, requiring $O(N^2)$ collision tests per timestep.

This project instead partitions the simulation domain into a uniform grid. During each timestep,

1. particles are assigned to grid cells,
2. collisions are checked within each cell,
3. neighbouring cells are searched to detect collisions across shared boundaries.

This greatly reduces the number of unnecessary collision tests while preserving collision detection between nearby particles.

---

## Performance

The current implementation has been tested using systems containing between **100** and **10,000** particles.

| Particles | Runtime (s) |
|----------:|------------:|
| 100 | 1.737 |
| 500 | 7.574 |
| 1,000 | 17.193 |
| 5,000 | 90.182 |
| 10,000 | 197.227 |
| 100,000 | 1587.430 |

These measurements suggest that runtime grows somewhat faster than perfectly linear, but substantially better than the quadratic growth expected from naïve all-pairs collision detection.

As expected for a pure Python implementation, performance is influenced not only by the collision algorithm but also by interpreter overhead, dictionary operations, memory allocation, and cache effects.

---

## Data Analysis

The accompanying notebook investigates

- evolution of particle speeds
- total kinetic energy
- equilibrium temperature estimation
- Maxwell–Boltzmann speed distribution
- runtime scaling with particle count

---

## Current Limitations

This project is intended primarily as a learning and research exercise.

Some limitations include

- pure Python implementation
- no periodic boundary conditions
- limited optimisation compared with compiled molecular dynamics software

---

## Future Work

Possible future improvements include

- Velocity Verlet integration
- Numba or Cython acceleration
- periodic boundary conditions
- pressure and diffusion calculations
- statistical goodness-of-fit tests for the Maxwell–Boltzmann distribution
- larger-scale simulations

---

## Requirements

- Python 3.x
- NumPy
- Pandas
- Matplotlib
- SciPy
- Jupyter Notebook

Install the required packages with

```bash
pip install -r requirements.txt
```

---

## Running the Simulation

```bash
python sim.py
```

Simulation data can then be analysed using the accompanying Jupyter notebook.

---

## Motivation

This project began as an investigation into how simple microscopic interactions give rise to familiar macroscopic behaviour described by statistical mechanics. Along the way, it also became an exercise in algorithm design, numerical methods, and performance analysis, including the implementation of spatial partitioning to reduce the computational cost of collision detection.

---

## License

Released under the MIT License.