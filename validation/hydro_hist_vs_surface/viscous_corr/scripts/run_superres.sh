#!/bin/bash
# Super-resolution ceiling, step 1 (GB10 grid check, no FNO): MUSIC's own history on the FNO
# grid (dx 0.3875 fm, deta 0.3125), refined before the surface finder (make_surfaces.py
# --upsample), hist_visc throughout. If refining MUSIC's coarse history spectrally does not
# move v2 and the jet wake towards MUSIC's surface (ref), FNO zero-shot super-resolution,
# which adds no Fourier content beyond the coarse grid's either, will not.
#
#   V0  hist_visc                     coarse grid (the baseline)
#   V1  hist_visc --lattice 0.1,0.19375,0.15625     coarse data, finer Cornelius lattice
#   V2  hist_visc --upsample 2,2,2 --upsample-kind linear
#   V3  hist_visc --upsample 2,2,1    (spectral, x and y)
#   V4  hist_visc --upsample 1,1,2    (spectral, eta)
#   V5  hist_visc --upsample 2,2,2    (spectral)
#
# ref (MUSIC's surface), ref_ideal and hist are regenerated with the same build, so that
# nothing is compared across builds; ref_old / hist_old are the 12-19 hadrons of the old
# build (7e05490), read-only links, as a check of the build change.
#   FILES="0001" ./run_superres.sh        # one file first (memory, time)
#   ./run_superres.sh                     # all ten (completed outputs are skipped)
set -o pipefail
S="$(cd "$(dirname "$0")" && pwd)"                         # these scripts
HVS="$(cd "$S/../.." && pwd)"                               # validation/hydro_hist_vs_surface
G=${GRID_CHECK:-$HOME/prod/hydro/grid_check_AuAu_0_10}      # the grid-check production
D=$G/data; SR=${OUT:-$G/superres}                           # its data (read-only), outputs
FILES=${FILES:-"0001 0002 0003 0004 0005 0006 0007 0008 0009 0010"}
P=${SURF_J:-3}                                              # make_surfaces processes (V5: 11.5 GB each)
export JS_EXAMPLE=${JS_EXAMPLE:-$HOME/Glacier/glacier/production}
export HDF5_USE_FILE_LOCKING=FALSE
O="--oversample 100 --n-frag 50 --correlated --keep-bits-p 12 --keep-bits-x 8"
ts() { TZ=America/New_York date +%H:%M:%S; }
mkdir -p $SR/logs $SR/ref $SR/ref_old $SR/hist_old
# exit codes: rc=$? before the echo ($(ts) would reset $?)
# links: the reference particlize + pair files (hadrons regenerated here); the old hadrons
for f in $FILES; do
  st=AuAu_0_10_jet_grid_$f
  ln -sf $D/${st}_particlize.h5 $D/$st.h5 $SR/ref/
  ln -sf $D/${st}_particlize.h5 $D/$st.h5 $D/${st}_hadrons_*.h5 $SR/ref_old/
  ln -sf $D/hist_vs_surface/hist/${st}_particlize.h5 $D/hist_vs_surface/hist/${st}_hadrons_*.h5 $SR/hist_old/
done
mk() {  # variant out-dir extra-args
  for f in $FILES; do echo $f; done | xargs -P $P -I{} env OMP_NUM_THREADS=$((20 / P)) \
    python $HVS/make_surfaces.py $1 $D/AuAu_0_10_jet_grid_{}_particlize.h5 \
    --out-dir $SR/$2 --skip-complete $3 >> $SR/logs/surf_$2.txt 2>&1
  rc=$?; echo "$(ts) surfaces $2 exit $rc"
}
mk ref_ideal ref_ideal ""
mk hist      hist      ""
mk hist_visc hist_visc "--viscous-gpu"
mk hist_visc V1 "--viscous-gpu --lattice 0.1,0.19375,0.15625"
mk hist_visc V2 "--viscous-gpu --upsample 2,2,2 --upsample-kind linear"
mk hist_visc V3 "--viscous-gpu --upsample 2,2,1 --upsample-kind spectral"
mk hist_visc V4 "--viscous-gpu --upsample 1,1,2 --upsample-kind spectral"
mk hist_visc V5 "--viscous-gpu --upsample 2,2,2 --upsample-kind spectral"
for v in ref ref_ideal hist hist_visc V1 V2 V3 V4 V5; do
  OMP_NUM_THREADS=1 python $JS_EXAMPLE/common/run_hadronize.py $SR/$v -j 4 $O --out-dir $SR/$v \
    > $SR/logs/hadronize_$v.txt 2>&1
  rc=$?; echo "$(ts) hadronize $v exit $rc"
done
VARS="ref ref_old ref_ideal hist hist_old hist_visc V1 V2 V3 V4 V5"
cd $HVS
python $S/analyze_base.py analyze.py --ref $SR/ref --variants-dir $SR --variants $VARS \
  --no-surface --out $SR/summary_superres.npz > $SR/logs/analyze.txt 2>&1
rc=$?; echo "$(ts) analysis exit $rc"
cd $SR
python $S/hadron_table.py summary_superres.npz --base ref --variants ${VARS#ref } > table_vs_ref_bg.txt 2>&1
python $S/hadron_table.py summary_superres.npz --base ref --variants ${VARS#ref } --leg jet > table_vs_ref_jet.txt 2>&1
python $S/superres_table.py summary_superres.npz --dirs $SR --variants $VARS > table_superres.txt 2>&1
python $S/superres_table.py summary_superres.npz --dirs $SR --variants hist_visc V1 V2 V3 V4 V5 ref \
  > table_superres_vs_V0.txt 2>&1
echo "$(ts) DONE"
