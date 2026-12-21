#!/bin/bash
# MUSIC's time per stage (profile_music.py): the jobs of run_fno_vs_music.sh (MUSIC, CPU surface)
# and run_fno_vs_music_timing.sh (MUSIC, --surface-gpu), 10 events each, 2 side by side as there,
# seeds 101-102, every log line stamped. Writes $OUT/timing/profile.
set -o pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
G=${GLACIER:-$HOME/Glacier/glacier}
B=${OUT:-$HOME/Glacier/fno_vs_music}/timing/profile; export OMP_NUM_THREADS=5
ts() { date +%H:%M:%S; }
music() { # name seed extra-flags
  python $HERE/profile_music.py run $B/logs/$1_seed$2.log -- python $G/production/prod_jet/run_prod_jet_single.py \
    --user-xml $G/production/config/AuAu_JS_tune_AA22_3d.xml --events 10 --reuse 1 --pthat-bins 30-40 \
    --seed $2 --string-gpu $3 --bulk-oversample 100 --n-frag 10 --outdir $B/$1; rc=$?; echo "$(ts) $1 seed $2 exit $rc"; }
mkdir -p $B/logs $B/music $B/music_sgpu
echo "$(ts) start"
music music 101 & music music 102 & wait
music music_sgpu 101 --surface-gpu & music music_sgpu 102 --surface-gpu & wait
for n in music music_sgpu; do
  python $HERE/profile_music.py parse $B/logs/${n}_seed101.log $B/logs/${n}_seed102.log --out $B/profile_$n.json
done
echo "$(ts) DONE"
