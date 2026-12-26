#!/bin/bash
# dijet_wake_delta.sh -- more Pb+Pb 0-30 % dijets for CMS HIN-25-012 on one NCSA Delta A40 node (4 x A40), with the
# settings of the RTX-box campaign (dijet_campaign_eta4p6.sh, 65,280 events), so that both samples can be combined.
# NOT RUN YET: P, time, disk and memory come from the pilot.
#   PILOT=1 sbatch --array=0 --time=01:30:00 dijet_wake_delta.sh   # 1 A40, 7 jobs x 80 events = 560 events
#   sbatch dijet_wake_delta.sh                                     # 4 A40s x 510 jobs x 80 = 163,200 events
#   DRY_RUN=1 bash dijet_wake_delta.sh                             # print the command, run nothing
# Resume: submit the same command again.
# Colorless must use eCMforHadronization 5020, as the first sample and its p+p. The drivers up to now set it to the
# collision energy; if the image's default is 2510 instead, set 5020 here before running.
#SBATCH --job-name=dijet_wake
#SBATCH --partition=gpuA40x4
#SBATCH --account=CHANGE_ME-delta-gpu
#SBATCH --gpus-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=58G
#SBATCH --time=24:00:00
#SBATCH --array=0-3
#SBATCH --output=dijet_wake_%A_%a.out
set -u
GLACIER=${GLACIER:-$HOME/glacier}
export WORK=${WORK:-/work/hdd/$USER/xscape_prod}
export GRID=${GRID:-$HOME/glacier-analysis/analysis/dijet/production/grid_PbPb_eta4p6.yaml}
export DRIVER=jet-wake XML=PbPb_0_10_jet.xml
export XML_SET="IS/grid_max_z=4.6 IS/MCGlauber/b_max=8.57 IS/MCGlauber/cenMax=30"
export P=${P:-7} OMP_THREADS=${OMP_THREADS:-2} STAGGER=12 USE_MPS=${USE_MPS:-1} MUSIC_CUDA_SYNC=block
export APPTAINERENV_MUSIC_VISCOUS_FUSED=1 EVENTS=80
if [ -n "${PILOT:-}" ]; then export CAMPAIGN=dijet_pilot NJOBS=${NJOBS:-7}
else export CAMPAIGN=dijet_d1 NJOBS=${NJOBS:-510}; fi
exec bash "$GLACIER/tools/slurm_prod_array.sh" -- \
  --pthat-bins 60-105,105-125,125-150,150-600 --jets-per-bin 10 --parton-ptmin 115 \
  --hadrons-only --oversample 40 --n-frag 40 --correlated --keep-primaries 0 \
  --eta-max 2.6 --no-x --hadron-keep-bits-p 12 --hadron-keep-bits-x 8 \
  --active-region-jet 0.1 --face-flux --string-gpu --surface-gpu
