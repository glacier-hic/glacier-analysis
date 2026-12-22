#!/bin/bash
# Super-resolution ceiling, step 2c: does refining the FNO's fields raise v2 once the FNO carries
# the short-wavelength power?  The grid check's 100 backgrounds predicted from their own
# tau_0 = 0.5 frame by the more-modes arms (glacier-ml-fno larger_check U400M48T_s1, U400M64T_s1)
# and, as the same-data baseline, U400_s1; each as in step 2a's F0 (the training grid) and F4
# (F0 refined spectrally 2,2,2 in the surface step), through the hist_visc chain on the background
# leg with the reference's seeds:
#   <arm>_F0, <arm>_F4  for  arm in U400 (U400_s1), M48T (U400M48T_s1), M64T (U400M64T_s1)
# compared with ref, hist_visc (V0), V5 (step 1) and U800_s2's F0, F4 (step 2a), read from $SR.
# Zero-shot variants are left out: step 2a found them equal to F4 (F3 ~ F4).
set -o pipefail
G=${GRID_CHECK:-$HOME/prod/hydro/grid_check_AuAu_0_10}
SR=${OUT:-$G/superres}
D=$G/data
RUNS_ROOT=${RUNS_ROOT:-$HOME/Glacier/glacier-ml-fno/workflow_torch/runs/larger_check}
ARMS=${ARMS:-"U400:U400_s1 M48T:U400M48T_s1 M64T:U400M64T_s1"}
FNO_PY=${FNO_PY:-$HOME/Glacier/glacier-ml-fno/python}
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

predict() {  # name run
  PYTHONPATH=$FNO_PY:${PYTHONPATH:-} python $S/superres_fno_predict.py $PAIRS --run $RUNS_ROOT/$2 \
    --refine 1,1,1 --out-dir $SR/fno_pred/$1 --skip-complete >> $SR/logs/predict_$1.txt 2>&1
  rc=$?; echo "$(ts) predict $1 ($2) exit $rc"
}
mk() {  # variant prediction extra-args
  for f in $FILES; do echo $f; done | xargs -P $P -I{} env OMP_NUM_THREADS=$((20 / P)) \
    python $HVS/make_surfaces.py hist_visc $D/AuAu_0_10_jet_grid_{}_particlize.h5 \
    --out-dir $SR/$1 --skip-complete --viscous-gpu --legs bg --bg-from $SR/fno_pred/$2 $3 \
    >> $SR/logs/surf_$1.txt 2>&1
  rc=$?; echo "$(ts) surfaces $1 exit $rc"
}

echo "$(ts) start"
NEWV=""
for a in $ARMS; do predict ${a%%:*}_F0 ${a#*:}; done
for a in $ARMS; do
  n=${a%%:*}
  mk ${n}_F0 ${n}_F0 ""
  mk ${n}_F4 ${n}_F0 "--upsample 2,2,2 --upsample-kind spectral"
  NEWV="$NEWV ${n}_F0 ${n}_F4"
done
for v in $NEWV; do
  OMP_NUM_THREADS=1 python $JS_EXAMPLE/common/run_hadronize.py $SR/$v -j 4 $O --out-dir $SR/$v \
    > $SR/logs/hadronize_$v.txt 2>&1
  rc=$?; echo "$(ts) hadronize $v exit $rc"
done
VARS="ref ref_ideal hist_visc V5 F0 F4$NEWV"
cd $HVS
python $S/analyze_base.py analyze.py --ref $SR/ref --variants-dir $SR --variants $VARS \
  --no-surface --out $SR/summary_superres_modes.npz > $SR/logs/analyze_modes.txt 2>&1
rc=$?; echo "$(ts) analysis exit $rc"
cd $SR
python $S/hadron_table.py summary_superres_modes.npz --base ref --variants ${VARS#ref } \
  > table_modes_vs_ref_bg.txt 2>&1
python $S/superres_table.py summary_superres_modes.npz --dirs $SR --bg-only \
  --variants $VARS > table_modes_superres.txt 2>&1
PRED="F0=$SR/fno_pred/F0"
for a in $ARMS; do PRED="$PRED ${a%%:*}_F0=$SR/fno_pred/${a%%:*}_F0"; done
python $S/superres_fno_spectra.py $PAIRS --pred $PRED --out $SR/spectra_modes.npz \
  > table_modes_spectra.txt 2>&1
rc=$?; echo "$(ts) spectra exit $rc"
echo "$(ts) DONE"
