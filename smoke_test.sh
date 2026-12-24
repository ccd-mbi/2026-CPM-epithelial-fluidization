#!/usr/bin/env bash
set -euo pipefail

code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
test_dir="$(mktemp -d "${TMPDIR:-/tmp}/cpm-smoke.XXXXXX")"
echo "Smoke-test output: $test_dir"
"${CXX:-g++}" -O2 -std=c++11 -DCPM_MCS_MAX=1 "$code_dir/main.cpp" -o "$test_dir/simulation"
(
    cd "$test_dir"
    ./simulation
)
test -s "$test_dir/polarity_axis/pol_axis0.dat"
test -s "$test_dir/sigma/sigma0.dat"
echo "Smoke test passed. The deposited default run still uses the reported MCS_MAX."
