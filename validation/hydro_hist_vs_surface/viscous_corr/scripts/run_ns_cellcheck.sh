#!/bin/bash
# Step 1a: Navier-Stokes pi, Pi from the history (ns_cellcheck.py) against MUSIC's own surface
# cells, all units of the 10 grid-check files, then the summary.
set -o pipefail
S="$(cd "$(dirname "$0")" && pwd)"                         # these scripts
G=${GRID_CHECK:-$HOME/prod/hydro/grid_check_AuAu_0_10}      # the grid-check production
NS=${OUT:-$G/ns_check}; D=$G/data                           # outputs, its data
mkdir -p $NS && cd $NS
seq -w 1 10 | sed "s/^/00/" | xargs -P 5 -I{} env OMP_NUM_THREADS=2 python $S/ns_cellcheck.py $D/AuAu_0_10_jet_grid_{}.h5 $D/AuAu_0_10_jet_grid_{}_particlize.h5 --leg bg --units all --out ns_{}_bg.npz > log_ns_cellcheck.txt 2>&1
python $S/ns_summary.py ns_00*_bg.npz > summary_bg.txt 2>&1
echo DONE
