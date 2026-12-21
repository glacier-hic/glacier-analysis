#!/bin/bash
# The timing of MUSIC vs FNO with all GPU options, beside run_fno_vs_music.sh's CPU defaults:
# the same settings (2 jobs x 5 threads, 50 events, 100 bulk samples, 10 Colorless passes),
# seeds 101-102. FNO: + --surface-gpu --viscous-gpu; MUSIC: + --surface-gpu. Writes $OUT/timing.
# Then: python timing_fno_vs_music.py $OUT --out ../results/timing_fno_vs_music.json
set -o pipefail
G=${GLACIER:-$HOME/Glacier/glacier}; P3D=$G/external/glacier-contrib/contribs/PyFnoHydro3d
RUN=${FNO_RUN:-$HOME/Glacier/glacier-ml-fno/workflow_torch/runs/larger_check/U400_s2}
B=${OUT:-$HOME/Glacier/fno_vs_music}/timing; export OMP_NUM_THREADS=5
ts() { date +%H:%M:%S; }
fno() { python $P3D/example/run_fno_live.py --run $RUN --user-xml $P3D/config/AuAu_0_10_fno_live_jet.xml \
  --pthat 30 40 --events 50 --seed $1 --string-gpu --oversample 100 --n-frag 10 --viscous \
  --surface-gpu --viscous-gpu \
  --out-dir $B/fno_gpu --workdir $B/fno_gpu/work/seed$1 > $B/logs/fno_gpu_seed$1.log 2>&1; rc=$?; echo "$(ts) fno_gpu seed $1 exit $rc"; }
music() { python $G/production/prod_jet/run_prod_jet_single.py --user-xml $G/production/config/AuAu_JS_tune_AA22_3d.xml \
  --events 50 --reuse 1 --pthat-bins 30-40 --seed $1 --string-gpu --surface-gpu --bulk-oversample 100 --n-frag 10 \
  --outdir $B/music_sgpu > $B/logs/music_sgpu_seed$1.log 2>&1; rc=$?; echo "$(ts) music_sgpu seed $1 exit $rc"; }
mkdir -p $B/logs $B/fno_gpu $B/music_sgpu
echo "$(ts) start"
fno 101 & fno 102 & wait
music 101 & music 102 & wait
echo "$(ts) DONE"
