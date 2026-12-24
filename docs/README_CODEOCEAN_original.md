# Cellular Potts model for epithelial collective migration

Source and analysis scripts accompanying *Transient contractility attenuation reprograms epithelial cells into a protrusion-driven state that drives tissue fluidization* (Sound WP et al.). This package is based on the corrected September 2026 Code Ocean source folder. The model and its reported default parameters are in `main.cpp` and `simulation_config.h`.

## Run the model

Requirements: a C++11 compiler such as `g++`. `gnuplot` is optional; it produces PNG visualizations. In Code Ocean, select `run` as the capsule's run file. From a local shell, run `bash run.sh` in this directory. The driver compiles the model and runs it with the reported default setting (`MCS_MAX = 4570`, `BASE_CONTRACTION = 0`, `BASE_PROTRUSION = 1`, `AXIS_NOISE = 0.2`). It does not modify the scientific model parameters.

Code Ocean retains files generated in `/results`, so the driver compiles and runs there. A local run writes to a dated `results/run-.../` directory. The executable writes these folders:

- `polarity_axis/`: per-cell centroid and polarity-vector tables, `pol_axis<MCS>.dat`.
- `sigma/`: lattice cell-ID maps.
- `cell_shape/`: cell-boundary segments.
- `png/`: optional visualizations when `gnuplot` is installed.

Each `polarity_axis` row is `center_x center_y polarity_vector_x polarity_vector_y`. The model writes frames every five Monte Carlo steps. The full run is computationally intensive and can generate substantial output. To check compilation and basic output quickly, run `bash smoke_test.sh`; it uses a one-step compile-time override and leaves the deposited full-run default intact.

## Correspondence to the manuscript and reviewer questions

- The perimeter is obtained by raw pixel-interface counting with a Moore eight-neighbor boundary rule; see `GetDeltaPeriphery` in `main.cpp`. It is a lattice-defined perimeter, without geometric interpolation.
- All reported simulations call `PolarityContractionProtrusion` with `flag=2`, the linear angular weighting branch. The unused `flag=1` branch is retained for provenance.
- The polarity update uses normalized centroid displacement, with alignment strength scaled by displacement magnitude divided by the square root of cell area; see `UpdateOfAxis` in `main.cpp` and the Mathematical modeling Methods.
- The y-direction periodic-boundary correction in `GetChangeVector` uses `mass_y` for both source and neighbor cells.

## Quantitative analysis

The four primary scripts in `analysis_pipeline/` provide the post-processing steps used for speed, directional order, MSD exponent, spatial velocity correlation length, shape–velocity alignment, and phase maps. Read `analysis_pipeline/README_analysis_pipeline.md` before running them.

The default capsule run generates **one** simulation at the parameter values above. It does not automatically regenerate every manuscript figure or the parameter sweep. The phase-map scripts require `Output.dat` files from runs across the parameter grid. The shape–velocity script requires a TrackMate-Cellpose `export.csv` generated from image stacks. These inputs are not part of the small source-code upload. The original analysis scripts in `analysis_pipeline/recovered_original_scripts/` are included for provenance; use the four documented primary scripts for the organized workflow.

The MATLAB scripts require MATLAB and the functions they call, including `xcorr2` (Signal Processing Toolbox) and `smooth` (Curve Fitting Toolbox). MATLAB and those toolboxes are **not** installed by the provided Code Ocean environment setup. Thus, the default Code Ocean run verifies and executes the C++ simulation, while the MATLAB analysis remains a documented separate step unless a suitable licensed MATLAB environment is configured.

## Files

- `main.cpp`, `simulation_config.h`: corrected CPM implementation and parameters.
- `run`, `run.sh`: Code Ocean entry point and local driver.
- `smoke_test.sh`: quick one-step check.
- `analysis_pipeline/`: documented quantitative scripts and provenance copies.
- `CODEOCEAN_SETUP.md`: upload and environment instructions.

## Contact

Tsuyoshi Hirashima, Mechanobiology Institute, National University of Singapore  
thira@nus.edu.sg

## Model scope

The CPM is a minimal model for comparing contractility-driven and protrusion-driven migration. Direct comparisons with experiments should account for the fact that it does not capture the full mechanochemical or topological complexity of DWO and BWO monolayers.

## November 2026 correction

The adhesion neighbourhood scan now uses local `tmp_y`, preserving the selected copy neighbour coordinate `nb_y`. The previous implementation overwrote this coordinate, which is subsequently used in polarity calculations and periodic-boundary bookkeeping. The adhesion calculation itself retains the same neighbourhood and energy formula. Simulation results must be regenerated and the manuscript comparisons reassessed before claiming that the main conclusions are unaffected.
