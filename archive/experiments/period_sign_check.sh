#!/usr/bin/env bash
# Run from any directory in a checkout with bash, Python 3 and a C++17 compiler.
set -euo pipefail
cd "$(dirname "$0")/.."
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
compiler=("${CXX:-g++}" -std=c++17 -O3 -Wall -Wextra)

python3 experiments/period_sign_constants.py
python3 experiments/period_sign_witness.py
python3 experiments/period_sign_transfer.py
for stem in pairs ten triples large_triples
do
    "${compiler[@]}" "experiments/period_sign_${stem}.cpp" -o "$work/$stem"
done
"${compiler[@]}" -DPERIOD_SIGN_ELEVEN experiments/period_sign_ten.cpp -o "$work/eleven"

"$work/triples"
"$work/large_triples"
for stem in pairs ten eleven
do
    "$work/$stem" --emit > "$work/$stem.out"
    grep -Ev '^[uvw] |^checkpoint |^target ' "$work/$stem.out"
done
python3 experiments/period_sign_unbalanced.py "$work/pairs.out" "$work/ten.out" "$work/eleven.out"
printf '%s\n' 'All period and determinant checks passed.'

