#!/bin/bash
# Run on Roihu, inside the repository folder:  bash scripts/run_figures.sh
set -e
../figenv/bin/python -I -c "import matplotlib, scipy, numpy; print('python packages ok')" || { echo "missing packages: run   pip install --user matplotlib scipy numpy   and try again"; exit 1; }
mkdir -p figures
../figenv/bin/python -I scripts/make_figures.py tables figures
../figenv/bin/python -I scripts/make_tree.py data/ani tables figures
( ulimit -s unlimited; ../figenv/bin/python -I scripts/make_tree_all.py data/ani tables figures )
ls -la figures
