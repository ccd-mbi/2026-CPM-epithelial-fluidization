# Computational and analysis code for epithelial tissue fluidization

Source code supporting the Cellular Potts model (CPM) and selected quantitative analysis associated with the manuscript:

> **Transient contractility attenuation followed by recovery reprograms epithelial cells into a protrusion-driven state that drives tissue fluidization**  
> Sound WP, Liu S, Ng N, Nguyen TP, Mishra PK, De P, Gupta AS, Miranda CMD, Hirashima T.  
> Manuscript under consideration at *Nature Communications* (2026).

**Repository status:** release candidate for archival on Zenodo; **scientific-validation and licensing checks remain outstanding** (see [RELEASE_CHECKLIST.md](RELEASE_CHECKLIST.md) and [SCIENTIFIC_VALIDATION_NOTICE.md](SCIENTIFIC_VALIDATION_NOTICE.md)).

## Contents

| Location | Description |
|---|---|
| `main.cpp`, `simulation_config.h` | C++11 Cellular Potts simulation code and parameters. |
| `run.sh`, `run` | Local / Code Ocean execution drivers. |
| `smoke_test.sh` | Short compilation and one-step output test. |
| `analysis_pipeline/` | MATLAB scripts for simulation post-processing, phase maps and shape–velocity analysis. |
| `analysis_pipeline/recovered_original_scripts/` | Original analysis scripts retained for provenance. |
| `docs/` | Code Ocean instructions, supplied revision notes and original README. |
| `CITATION.cff` | Machine-readable citation metadata; DOI to be added after Zenodo release. |

## Running the simulation

Requires Linux/macOS with `g++` (C++11). Optional: `gnuplot` for visualizations. From this repository directory:

```bash
bash smoke_test.sh    # short technical test (does not validate research results)
bash run.sh           # full default simulation; intensive computation and outputs
```

The default documented simulation settings are `MCS_MAX = 4570`, `BASE_CONTRACTION = 0`, `BASE_PROTRUSION = 1`, `AXIS_NOISE = 0.2`. Executions generate `.dat` tables and visualization output in a local timestamped `results/` directory; **generated numerical data are not deposited in this repository**.

Quantitative MATLAB analyses require MATLAB and relevant toolbox functions, including `xcorr2` (Signal Processing Toolbox) and `smooth` (Curve Fitting Toolbox). They also require additional inputs not present in this source-only archive: parameter-sweep `Output.dat` files and/or TrackMate–Cellpose `export.csv`. The supplied scripts are therefore **not** an independently executable recreation of every figure. Detailed instructions are in [analysis_pipeline/README_analysis_pipeline.md](analysis_pipeline/README_analysis_pipeline.md).

## Important scientific qualification

The supplied original package documents a November 2026 correction to the `AdhesionEnergy2D` neighbourhood scan. The targeted regression checks reported in the supplied notes do **not** establish the impact on full simulation results; the parameter scans and manuscript comparisons have not been rerun. Do not interpret the presence of this code as evidence that earlier numerical conclusions were revalidated. See [SCIENTIFIC_VALIDATION_NOTICE.md](SCIENTIFIC_VALIDATION_NOTICE.md).

## Availability and citation

Planned permanent archive: Zenodo, linked to a tagged GitHub release. **No DOI has been issued for this repository yet.** After the first release is archived, cite the release-specific DOI in the manuscript and update `CITATION.cff` if desired.

Licensing: **author/institutional approval is required before public release.** The original ZIP contains no software license file. See [LICENSE_DECISION.md](LICENSE_DECISION.md). Do not assume an open-source license is already granted.

## Contact

Tsuyoshi Hirashima, Mechanobiology Institute / Department of Physiology, National University of Singapore (thira@nus.edu.sg).
