#!/usr/bin/env bash
# Pb+Pb 0-30 % dijets for CMS HIN-25-012, MUSIC box |eta_s| < 4.6: 2 GPUs x 408 jobs x 80 events = 65,280 events,
# 7 jobs per GPU (2 x RTX 3090, 24 cores, 125 GB; ~9 h). Both hydro legs use the same box.
#   GLACIER=<glacier checkout> W=<output folder> ./dijet_campaign_eta4p6.sh       (DRY=1: dry run)
# Restart: the same command (finished jobs are skipped). Stop: kill $(cat $W/pids).
# Seeds: a new random one per job, recorded in $W/seeds_used.tsv and in every file.
# The guard stops the campaign when another user computes on a GPU or host memory < 8 GB or disk < 40 GB free.
HERE=$(cd "$(dirname "$0")" && pwd)
GLACIER=${GLACIER:-$HOME/Glacier/glacier}; W=${W:-$HOME/prod_test/PbPb_0_30_dijet}; NJOBS=${NJOBS:-408}
source ~/miniforge3/etc/profile.d/conda.sh; conda activate "${CONDA_ENV:-js_fno}"
unset PYTHONPATH LD_LIBRARY_PATH XSCAPE JETSCAPE_BUILD
export CUDA_DEVICE_ORDER=PCI_BUS_ID OMP_NUM_THREADS=3 MUSIC_CUDA_SYNC=block
export MUSIC_VISCOUS_FUSED=1 TAG_PREFIX=PbPb_0_30_dijet_seed
export LBT_TABLE_CACHE=${LBT_TABLE_CACHE:-$HOME/prod_test/lbt_cache/lbt_tables_v1.bin}
GRID=$HERE/grid_PbPb_eta4p6.yaml
mkdir -p "$W"; cd "$GLACIER/production/prod_jet" || exit 1
rm -f "$W/DONE"; P=()
for g in 0 1; do
  U=$(nvidia-smi -i $g --query-gpu=uuid --format=csv,noheader)
  CUDA_VISIBLE_DEVICES=$U MPS_DIR=/tmp/mps-dj-$g \
  ./run_jobs.sh -j 7 --mps --stagger 12 --campaign c01_gpu$g ${DRY:+--dry-run} \
    $NJOBS 80 0 "$W/gpu$g" \
    --user-xml ../config/PbPb_0_10_jet.xml --grid "$GRID" --xml-set IS/grid_max_z=4.6 \
    --xml-set IS/MCGlauber/b_max=8.57 --xml-set IS/MCGlauber/cenMax=30 \
    --pthat-bins 60-105,105-125,125-150,150-600 --jets-per-bin 10 --parton-ptmin 115 \
    --hadrons-only --oversample 40 --n-frag 40 --correlated --keep-primaries 0 \
    --eta-max 2.6 --no-x --hadron-keep-bits-p 12 --hadron-keep-bits-x 8 \
    --active-region-jet 0.1 --face-flux --string-gpu --surface-gpu \
    >> "$W/runner$g.log" 2>&1 & P+=($!)
done
[ -n "$DRY" ] && { wait; exit; }
echo "${P[@]}" > "$W/pids"
( while sleep 20; do
    for p in $(nvidia-smi --query-compute-apps=pid --format=csv,noheader); do u=$(ps -o user= -p $p)
      [ -n "$u" ] && [ "$u" != "$(id -un)" ] && { echo "$(date) other user $u on a GPU (pid $p): stopping"; kill "${P[@]}"; exit; }; done
    awk '/MemAvailable/{exit !($2<8*1048576)}' /proc/meminfo && { echo "$(date) less than 8 GB memory free: stopping"; kill "${P[@]}"; exit; }
    [ $(df --output=avail -k "$W" | tail -1) -lt $((40*1048576)) ] && { echo "$(date) less than 40 GB disk free: stopping"; kill "${P[@]}"; exit; }
  done ) >> "$W/guard.log" 2>&1 & G=$!
wait "${P[@]}"; kill $G 2>/dev/null; echo "ended $(date)" > "$W/DONE"
