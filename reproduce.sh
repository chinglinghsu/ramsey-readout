#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d "$PWD/run.XXXXXXXX")
echo "Run directory: $out"
cp src/*.py src/types.cpp "$out/"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
unset PYTHONOPTIMIZE
(
  cd "$out"
  g++ -O3 -fPIC -shared types.cpp -o libtypes.so
  python analyze.py
  python figures.py > curves.txt
  python memory.py
  python window.py > window.txt
)
python validate.py "$out"
