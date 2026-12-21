#!/bin/bash
# Step 1c (bulk only): ref_no_shear (existing variant), ref_nsbulk, hist_nsbulk; hadronized with
# the reference's settings; analyzed together with ref, ref_ideal, hist (already made).
set -o pipefail
S="$(cd "$(dirname "$0")" && pwd)"                         # these scripts
HVS="$(cd "$S/../.." && pwd)"                               # validation/hydro_hist_vs_surface
G=${GRID_CHECK:-$HOME/prod/hydro/grid_check_AuAu_0_10}      # the grid-check production
NS=${OUT:-$G/ns_check}; D=$G/data; V=$NS/variants           # outputs, its data, the variants
export JS_EXAMPLE=${JS_EXAMPLE:-$HOME/Glacier/glacier/production}   # glacier's production tree
mkdir -p $V
O="--oversample 100 --n-frag 50 --correlated --keep-bits-p 12 --keep-bits-x 8"
ln -sfn $D/hist_vs_surface/ref_ideal $V/ref_ideal
ln -sfn $D/hist_vs_surface/hist $V/hist
ts() { TZ=America/New_York date +%H:%M:%S; }

echo "$(ts) surfaces"
python $HVS/make_surfaces.py ref_no_shear $D --out-dir $V/ref_no_shear --skip-complete > $NS/log_ref_no_shear.txt 2>&1 &
seq -w 1 10 | sed 's/^/00/' | xargs -P 5 -I{} env OMP_NUM_THREADS=2 python $S/ns_variant.py ref_nsbulk $D $D $V/ref_nsbulk --files {} >> $NS/log_ref_nsbulk.txt 2>&1
seq -w 1 10 | sed 's/^/00/' | xargs -P 5 -I{} env OMP_NUM_THREADS=2 python $S/ns_variant.py hist_nsbulk $D/hist_vs_surface/hist $D $V/hist_nsbulk --files {} >> $NS/log_hist_nsbulk.txt 2>&1
wait
echo "$(ts) surfaces done: $(ls $V/ref_no_shear/*_particlize.h5 | wc -l) $(ls $V/ref_nsbulk/*_particlize.h5 | wc -l) $(ls $V/hist_nsbulk/*_particlize.h5 | wc -l)"

for v in ref_no_shear ref_nsbulk hist_nsbulk; do
  echo "$(ts) hadronize $v"
  OMP_NUM_THREADS=5 python $JS_EXAMPLE/common/run_hadronize.py $V/$v -j 4 $O > $NS/log_hadronize_$v.txt 2>&1
  rc=$?; echo "$(ts) hadronize $v exit $rc"
done

echo "$(ts) analysis"
cd $HVS
python $S/analyze_base.py analyze.py --ref $D --variants-dir $V \
  --variants ref ref_ideal hist ref_no_shear ref_nsbulk hist_nsbulk --no-surface \
  --out $NS/summary_nsbulk.npz > $NS/log_analyze_nsbulk.txt 2>&1
rc=$?; echo "$(ts) analysis exit $rc"
echo "$(ts) DONE"
