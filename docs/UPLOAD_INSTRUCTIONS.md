# Prepared Code Ocean upload

Upload **all contents of `code/`** into the capsule's `/code` folder. Select `run` as the run file. The folder contains the corrected C++ model, its settings, the Code Ocean driver, and the documented MATLAB analysis scripts.

The optional `environment/postInstall` belongs in Code Ocean's Environment Editor, not in `/code`. Use it only if PNG visualization through `gnuplot` is desired. A C++11 compiler is required.

Do not upload `260903CodeOcean_excluded_from_upload_20260903/`: it contains about 1.3 GB of generated simulation output and redundant files. The package's default run regenerates raw simulation output in `/results`.

The package is ready for source-code upload and a C++ reproducible run. It is **not** an automatic regeneration of every manuscript figure: parameter-sweep output and TrackMate-Cellpose exports are absent, and MATLAB with the required toolboxes must be provided separately for the analysis scripts. See `code/README.md` for details.

## Changes from `260903CodeOcean`

- Added a Code Ocean `run` entry point and routed simulation output to `/results` during capsule runs.
- Kept the model's reported default parameters and `flag=2` migration-energy branch. A compile-time `CPM_MCS_MAX` override is available only for the one-step smoke test.
- Replaced fresh-run output cleanup commands with directory creation, avoiding missing-file errors and deletion of earlier local output.
- Clarified the MATLAB/toolbox and input-data requirements in the documentation.
- Omitted Finder `.DS_Store` files. The original seven recovered scripts remain in `analysis_pipeline/recovered_original_scripts/` for provenance.

Validation on 22 September 2026: C++11 compile and one-step model execution completed, producing nonempty `polarity_axis` and `sigma` output. The full 4570-step run and MATLAB analysis were not run locally.
