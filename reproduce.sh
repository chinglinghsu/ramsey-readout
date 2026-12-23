#!/usr/bin/env bash
set -euo pipefail
python_bin="${PYTHON:-python3}"
cd "$(dirname "$0")"
out=$(mktemp -d "$PWD/run.XXXXXXXX")
echo "Run directory: $out"
cp src/*.py src/types.cpp "$out/"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
unset PYTHONOPTIMIZE
(
  cd "$out"
  g++ -O3 -fPIC -shared types.cpp -o libtypes.so
  "$python_bin" analyze.py
  "$python_bin" figures.py > curves.txt
  "$python_bin" memory.py
  "$python_bin" window.py > window.txt
  "$python_bin" readout.py
  "$python_bin" scan.py
)
"$python_bin" validate.py "$out"
