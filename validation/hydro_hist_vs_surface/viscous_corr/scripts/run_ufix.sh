#!/bin/bash
set -o pipefail
S="$(cd "$(dirname "$0")" && pwd)"                         # these scripts
HVS="$(cd "$S/../.." && pwd)"                               # validation/hydro_hist_vs_surface
G=${GRID_CHECK:-$HOME/prod/hydro/grid_check_AuAu_0_10}      # the grid-check production
NS=${OUT:-$G/ns_check}; D=$G/data; V=$NS/variants           # outputs, its data, the variants
export JS_EXAMPLE=${JS_EXAMPLE:-$HOME/Glacier/glacier/production}   # glacier's production tree
mkdir -p $V
O="--oversample 100 --n-frag 50 --correlated --keep-bits-p 12 --keep-bits-x 8"
ts() { TZ=America/New_York date +%H:%M:%S; }
echo "$(ts) surfaces"
seq -w 1 10 | sed 's/^/00/' | xargs -P 10 -I{} env OMP_NUM_THREADS=2 python $S/ufix_variant.py $V/hist_relax $D $V/hist_relax_ufix --files {} >> $NS/log_ufix.txt 2>&1
echo "$(ts) hadronize"
OMP_NUM_THREADS=5 python $JS_EXAMPLE/common/run_hadronize.py $V/hist_relax_ufix -j 4 $O > $NS/log_hadronize_hist_relax_ufix.txt 2>&1
rc=$?; echo "$(ts) hadronize exit $rc"
cd $HVS
python $S/analyze_base.py analyze.py --ref $D --variants-dir $V \
  --variants ref ref_ideal hist ref_no_shear ref_nsbulk hist_nsbulk ref_relax hist_relax hist_relax_ufix --no-surface \
  --out $NS/summary_ufix.npz > $NS/log_analyze_ufix.txt 2>&1
rc=$?; echo "$(ts) analysis exit $rc"
cd $NS; python $S/hadron_table.py summary_ufix.npz --base ref --variants hist hist_relax hist_relax_ufix ref_relax > table_ufix_vs_ref.txt 2>&1
echo "$(ts) DONE"
