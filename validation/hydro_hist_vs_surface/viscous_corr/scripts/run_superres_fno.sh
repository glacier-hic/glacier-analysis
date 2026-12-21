#!/bin/bash
# Super-resolution ceiling, step 2a: zero-shot FNO super-resolution (README.md). The grid
# check's 100 backgrounds predicted by U800_s2 from their own tau_0 = 0.5 frame
# (superres_fno_predict.py), then the hist_visc chain of step 1 on the background leg alone
# (make_surfaces.py --bg-from --legs bg), hadronized with the reference's seeds:
#   F0  U800_s2 on the training grid (64 x 64 x 32)
#   F1  zero-shot on the grid refined 2,2,1     F2  1,1,2     F3  2,2,2
#   F4  F0's output refined spectrally 2,2,2 afterwards (make_surfaces --upsample)
# compared with ref (MUSIC's surface), hist_visc (V0) and V5 of step 1 (run_superres.sh,
# which must have run: ref, ref_ideal, hist_visc, V5 are read from $SR).
# Needs glacierfno with FnoPredictor(refine=) (glacier-ml-fno branch zero-shot-superres):
# FNO_PY=<that checkout>/python.  F3 takes ~61 s and 72 GB (GPU) per background on the GB10.
set -o pipefail
G=${GRID_CHECK:-$HOME/prod/hydro/grid_check_AuAu_0_10}
SR=${OUT:-$G/superres}
D=$G/data
RUN=${FNO_RUN:-$HOME/Glacier/glacier-ml-fno/workflow_torch/runs/larger_check/U800_s2}
FNO_PY=${FNO_PY:-$HOME/Glacier/glacier-ml-fno-superres/python}
FILES=${FILES:-"0001 0002 0003 0004 0005 0006 0007 0008 0009 0010"}
P=${SURF_J:-3}
S=$(cd "$(dirname "$0")" && pwd)
HVS=$(cd "$S/../.." && pwd)
export JS_EXAMPLE=${JS_EXAMPLE:-$HOME/Glacier/glacier/production}
export HDF5_USE_FILE_LOCKING=FALSE
O="--oversample 100 --n-frag 50 --correlated --keep-bits-p 12 --keep-bits-x 8"
ts() { TZ=America/New_York date +%H:%M:%S; }
mkdir -p $SR/logs $SR/fno_pred
PAIRS=$(for f in $FILES; do echo $D/AuAu_0_10_jet_grid_$f.h5; done)

predict() {  # name refine
  PYTHONPATH=$FNO_PY python $S/superres_fno_predict.py $PAIRS --run $RUN --refine $2 \
    --out-dir $SR/fno_pred/$1 --skip-complete >> $SR/logs/predict_$1.txt 2>&1
  rc=$?; echo "$(ts) predict $1 exit $rc"
}
mk() {  # variant prediction extra-args
  for f in $FILES; do echo $f; done | xargs -P $P -I{} env OMP_NUM_THREADS=$((20 / P)) \
    python $HVS/make_surfaces.py hist_visc $D/AuAu_0_10_jet_grid_{}_particlize.h5 \
    --out-dir $SR/$1 --skip-complete --viscous-gpu --legs bg --bg-from $SR/fno_pred/$2 $3 \
    >> $SR/logs/surf_$1.txt 2>&1
  rc=$?; echo "$(ts) surfaces $1 exit $rc"
}

echo "$(ts) start"
predict F0 1,1,1
predict F1 2,2,1
predict F2 1,1,2
predict F3 2,2,2
mk F0 F0 ""
mk F1 F1 ""
mk F2 F2 ""
mk F3 F3 ""
mk F4 F0 "--upsample 2,2,2 --upsample-kind spectral"
for v in F0 F1 F2 F3 F4; do
  OMP_NUM_THREADS=1 python $JS_EXAMPLE/common/run_hadronize.py $SR/$v -j 4 $O --out-dir $SR/$v \
    > $SR/logs/hadronize_$v.txt 2>&1
  rc=$?; echo "$(ts) hadronize $v exit $rc"
done
VARS="ref ref_ideal hist_visc V5 F0 F1 F2 F3 F4"
cd $HVS
python $S/analyze_base.py analyze.py --ref $SR/ref --variants-dir $SR --variants $VARS \
  --no-surface --out $SR/summary_superres_fno.npz > $SR/logs/analyze_fno.txt 2>&1
rc=$?; echo "$(ts) analysis exit $rc"
cd $SR
python $S/hadron_table.py summary_superres_fno.npz --base ref --variants ${VARS#ref } \
  > table_fno_vs_ref_bg.txt 2>&1
python $S/superres_table.py summary_superres_fno.npz --dirs $SR --bg-only \
  --variants $VARS > table_fno_superres.txt 2>&1
python $S/superres_table.py summary_superres_fno.npz --dirs $SR --bg-only \
  --variants F0 F1 F2 F3 F4 hist_visc V5 ref > table_fno_vs_F0.txt 2>&1
python $S/superres_fno_spectra.py $PAIRS --pred F0=$SR/fno_pred/F0 F1=$SR/fno_pred/F1 \
  F2=$SR/fno_pred/F2 F3=$SR/fno_pred/F3 --out $SR/spectra_fno.npz > table_fno_spectra.txt 2>&1
rc=$?; echo "$(ts) spectra exit $rc"
echo "$(ts) DONE"
