#!/usr/bin/env bash
set -euo pipefail

code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Code Ocean starts the run in /code and retains files written to /results.
# Locally, keep each run in its own results directory beside the source.
if [[ -n "${CPM_OUTPUT_DIR:-}" ]]; then
    output_dir="$CPM_OUTPUT_DIR"
elif [[ -d /results && ( "$code_dir" == /code || "$code_dir" == /root/capsule/code ) ]]; then
    output_dir=/results
else
    output_dir="$code_dir/results/run-$(date +%Y%m%d-%H%M%S)"
fi

mkdir -p "$output_dir"
output_dir="$(cd "$output_dir" && pwd)"
if [[ "$output_dir" == "$code_dir" ]]; then
    echo "Output directory must differ from the code directory." >&2
    exit 1
fi

echo "Compiling the reported CPM source with C++11"
"${CXX:-g++}" -O2 -std=c++11 "$code_dir/main.cpp" -o "$output_dir/simulation"

echo "Running the CPM in $output_dir"
(
    cd "$output_dir"
    ./simulation
)

echo "Generated output:"
for folder in png cell_shape sigma polarity_axis; do
    if [[ -d "$output_dir/$folder" ]]; then
        count="$(find "$output_dir/$folder" -type f | wc -l | tr -d ' ')"
        echo "  $folder: $count files"
    else
        echo "  $folder: not generated"
    fi
done
