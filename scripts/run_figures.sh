#!/bin/bash
# Run on Roihu, inside the repository folder:  bash scripts/run_figures.sh
set -e
PY=../figenv/bin/python
$PY -I -c "import matplotlib, scipy, numpy, pandas; print('python packages ok')"
mkdir -p figures
rm -f figures/Fig*.png figures/Fig*.pdf
$PY -I scripts/make_figures.py tables figures
ls figures
