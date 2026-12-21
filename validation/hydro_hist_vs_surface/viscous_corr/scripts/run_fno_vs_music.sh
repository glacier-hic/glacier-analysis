#!/bin/bash
# MUSIC vs FNO (U400_s2 + --viscous) on the Mac, 0-10 % Au+Au with jets (pTHat 30-40),
# 4 seeds x 50 events per route, 100 bulk samples, 10 Colorless passes; 2 jobs at a time.
set -o pipefail
G=${GLACIER:-$HOME/Glacier/glacier}; P3D=$G/external/glacier-contrib/contribs/PyFnoHydro3d
RUN=${FNO_RUN:-$HOME/Glacier/glacier-ml-fno/workflow_torch/runs/larger_check/U400_s2}
B=${OUT:-$HOME/Glacier/fno_vs_music}; export OMP_NUM_THREADS=5
ts() { date +%H:%M:%S; }
music() { python $G/production/prod_jet/run_prod_jet_single.py --user-xml $G/production/config/AuAu_JS_tune_AA22_3d.xml \
  --events 50 --reuse 1 --pthat-bins 30-40 --seed $1 --string-gpu --bulk-oversample 100 --n-frag 10 \
  --outdir $B/music > $B/logs/music_seed$1.log 2>&1; rc=$?; echo "$(ts) music seed $1 exit $rc"; }
fno() { python $P3D/example/run_fno_live.py --run $RUN --user-xml $P3D/config/AuAu_0_10_fno_live_jet.xml \
  --pthat 30 40 --events 50 --seed $1 --string-gpu --oversample 100 --n-frag 10 --viscous \
  --out-dir $B/fno --workdir $B/fno/work/seed$1 > $B/logs/fno_seed$1.log 2>&1; rc=$?; echo "$(ts) fno seed $1 exit $rc"; }
mkdir -p $B/logs $B/music $B/fno
echo "$(ts) start"
music 101 & music 102 & wait
music 103 & music 104 & wait
fno 101 & fno 102 & wait
fno 103 & fno 104 & wait
echo "$(ts) DONE"
