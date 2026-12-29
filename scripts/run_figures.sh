#!/bin/bash
# Run on Roihu, inside the repository folder:  bash scripts/run_figures.sh
set -e
PY=../figenv/bin/python
$PY -I -c "import matplotlib, scipy, numpy, pandas; print('python packages ok')"
mkdir -p figures figures_gt
rm -f figures/Fig*.png figures/Fig*.pdf figures/FigS1*
$PY -I scripts/make_figures.py tables figures
$PY -I scripts/make_tree.py data/ani tables figures
( ulimit -s unlimited; $PY -I scripts/make_tree_all.py data/ani tables figures )
( ulimit -s unlimited; $PY -I scripts/make_tree_gt.py ../gt_tree/infer/pathogen.unrooted.tree data/ani tables figures_gt )
ls figures figures_gt
