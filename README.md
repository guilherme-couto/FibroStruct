# FibroStruct: Structural and Kinematic Analysis of Cardiac Fibrosis

A computational tool designed to evaluate the topological and structural properties of 2D cardiac fibrosis meshes. This project uses Breadth-First Search (BFS) and Cellular Automata (CA) to quantify how different histological patterns of fibrosis disrupt wavefront propagation and alter tissue kinematics.

## Overview

Cardiac fibrosis creates complex structural barriers that delay electrical propagation. Rather than solving complex differential equations, **FibroStruct** isolates the geometric and topological impact of these barriers through two primary approaches:

1.  **Structural Analysis (Topology & Percolation):** Uses BFS to determine the percolation threshold ($p_c$) of different fibrosis patterns and measures the pure geometric tortuosity (shortest path length vs. macroscopic distance).
2.  **Kinematic Analysis (Cellular Automata):** Utilizes a vectorized, kernel-based Cellular Automata engine to simulate a simplified electrical wavefront. It tracks:
    * **Source-Sink Mismatch:** Calculates local geometric expansion ratios ($N_{sink}/N_{source}$) where the wavefront is forced to expand abruptly.
    * **Wavefront Collisions (UDBs):** Detects functional collision events where the wave is blocked by refractory tissue.
    * **Conduction Velocity (CV) Drop:** Compares the theoretical structural speed against the actual delayed kinematic speed.

## Prerequisites and Dependencies

The pipeline requires **GNU Octave** for mesh generation and **Python 3.x** for analysis.

* **Octave:** `octave-cli` is required to run the Perlin noise-based GNT framework that generates the `.alg` grids.
* **Python Libraries:**
    * `numpy`, `pandas`, `scipy` (Data structures and vectorized convolution)
    * `matplotlib`, `seaborn` (Data visualization)
    * `concurrent.futures` (Parallel processing)

## Usage

The framework consists of an orchestration script for generating and evaluating the meshes, and an analysis script for plotting the data.

### 1. Unified Simulation Engine
The `unified_fibrosis_analysis.py` script manages the generation of `.alg` files via Octave and runs the BFS and CA evaluations in parallel.

**Example Command:**
```bash
python3 unified_fibrosis_analysis.py --ftype diffuse --run_percolation --run_ca --min_den 0.1 --max_den 0.8 --dens_step 0.05 --num_seeds 100 --critical_ratio 9.0 --workers 16
```

* `--run_percolation / --run_ca`: Flags to enable structural (BFS) and/or kinematic (CA) evaluation.
* `--critical_ratio`: The expansion ratio threshold used to register a severe source-sink mismatch.

### 2. Data Analysis and Visualization

The analyze_unified_data.py script reads the output CSVs and generates structured plots, including sigmoid curve fitting for percolation thresholds and kinematic delay comparisons, along with a statistical text report.

**Example Command:**
```bash
python3 analyze_unified_data.py --input_dir unified_batches/full/analysis
```

## Output Structure

* Running the analysis script yields the following subdirectories:
    * `/percolation/`: Sigmoid fits for percolation thresholds ($p_c$).
    * `/tortuosity/`: BFS shortest and average path lengths relative to domain size.
    * `/kinematics/`: Unblocked (structural) vs. Blocked (functional) conduction velocities.
    * `/distributions/`: Histograms and boxplots showing variance across randomly generated seeds.
    * `comprehensive_statistical_report.txt`: Extracted descriptive statistics and Kruskal-Wallis significance tests.