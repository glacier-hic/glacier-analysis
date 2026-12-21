#!/bin/bash
# Step 1c (full): ref_relax, hist_relax (pi and Pi relaxed along the history), hadronized and
# analyzed with ref, ref_ideal, hist, ref_no_shear, ref_nsbulk, hist_nsbulk.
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
seq -w 1 10 | sed 's/^/00/' | xargs -P 5 -I{} env OMP_NUM_THREADS=2 python $S/ns_variant.py ref_relax $D $D $V/ref_relax --files {} >> $NS/log_ref_relax.txt 2>&1 &
seq -w 1 10 | sed 's/^/00/' | xargs -P 5 -I{} env OMP_NUM_THREADS=2 python $S/ns_variant.py hist_relax $D/hist_vs_surface/hist $D $V/hist_relax --files {} >> $NS/log_hist_relax.txt 2>&1 &
wait
echo "$(ts) surfaces done: $(ls $V/ref_relax/*_particlize.h5 | wc -l) $(ls $V/hist_relax/*_particlize.h5 | wc -l)"
for v in ref_relax hist_relax; do
  echo "$(ts) hadronize $v"
  OMP_NUM_THREADS=5 python $JS_EXAMPLE/common/run_hadronize.py $V/$v -j 4 $O > $NS/log_hadronize_$v.txt 2>&1
  rc=$?; echo "$(ts) hadronize $v exit $rc"
done
echo "$(ts) analysis"
cd $HVS
python $S/analyze_base.py analyze.py --ref $D --variants-dir $V \
  --variants ref ref_ideal hist ref_no_shear ref_nsbulk hist_nsbulk ref_relax hist_relax --no-surface \
  --out $NS/summary_relax.npz > $NS/log_analyze_relax.txt 2>&1
rc=$?; echo "$(ts) analysis exit $rc"
cd $NS
python $S/hadron_table.py summary_relax.npz --base ref --variants ref_ideal hist hist_nsbulk ref_relax hist_relax > table_relax_vs_ref.txt 2>&1
python $S/hadron_table.py summary_relax.npz --base ref --variants ref_relax hist_relax --leg jet > table_relax_vs_ref_jet.txt 2>&1
echo "$(ts) DONE"
