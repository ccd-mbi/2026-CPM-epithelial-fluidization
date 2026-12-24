# Code Ocean upload setup

1. Upload the **contents of this `code/` directory** into the capsule's `/code` folder, preserving `analysis_pipeline/`. Do not upload the 1.3 GB `generated_outputs/` archive or the `redundant_files/` folder from the excluded local directory.
2. In the Code Ocean Environment Editor, choose a Linux environment with a C++11 compiler (`g++`). Add `gnuplot` only if PNG visualization is desired. If package installation requires a post-install script, use the separate `environment/postInstall` file supplied with the prepared package as the Environment Editor's post-install script. A copy placed under `/code` will not install packages automatically.
3. Select the `run` file as the capsule's run file, or configure the capsule to execute `bash run` from `/code`.
4. Build the environment and start a reproducible run. The driver compiles and runs the C++ model and places generated `polarity_axis/`, `sigma/`, `cell_shape/`, and optional `png/` output under `/results`.
5. Inspect the run log and output. The full default simulation uses the reported parameters and may take substantial compute time and storage. For a quick local code check, use `bash smoke_test.sh` instead of the full run.

The MATLAB scripts in `analysis_pipeline/` are supplied to address the reviewer request for quantitative post-processing code. The default run does not call MATLAB. See `README.md` and `analysis_pipeline/README_analysis_pipeline.md` for the required input layouts, MATLAB toolboxes, and scope of the provided workflow.
