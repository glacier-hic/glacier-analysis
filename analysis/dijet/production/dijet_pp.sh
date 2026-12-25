#!/usr/bin/env bash
# The p+p reference of dijet_campaign_eta4p6.sh: PP19 at 5.02 TeV, the same pThat windows and parton cut, 200 files x 500
# events, fixed seeds 7701001 ... 7701200 (they repeat the hard events and showers; the fragmentation draws new seeds in
# every file). CPU only (~20 min with 14 processes, 5 GB).
#   GLACIER=<glacier checkout> W=<output folder> ./dijet_pp.sh        Restart: the same command (finished files are kept).
GLACIER=${GLACIER:-$HOME/Glacier/glacier}; export W=${W:-$HOME/prod_test/pp_5020_dijet}; NP=${NP:-14}; NFILES=${NFILES:-200}
source ~/miniforge3/etc/profile.d/conda.sh; conda activate "${CONDA_ENV:-js_fno}"; unset PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1; mkdir -p "$W/logs"; cd "$GLACIER/production/prod_jet" || exit 1
one() {
  b=pp_5020_dijet_$(printf %03d "$1"); [ -f "$W/$b.done" ] && return
  nice -n 19 python run_prod_vacuum.py --events 500 --seed $((7701000 + $1)) --user-xml ../config/pp19_5020.xml \
    --pthat-bins 60-105,105-125,125-150,150-600 --parton-ptmin 115 --n-frag 40 --no-x --hadron-keep-bits-p 12 \
    --eta-max 2.6 --outdir "$W" --out "$b.h5" > "$W/logs/$b.log" 2>&1 && touch "$W/$b.done" || echo "failed $b"
}
export -f one; seq 1 "$NFILES" | xargs -P "$NP" -I{} bash -c 'one {}'
echo "finished files: $(ls "$W"/*.done | wc -l) of $NFILES"
