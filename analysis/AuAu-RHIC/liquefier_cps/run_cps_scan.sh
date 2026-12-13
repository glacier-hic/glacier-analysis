#!/usr/bin/env bash
# run_cps_scan.sh -- the close-pair-shift value scan: arm A's partons re-hadronized with Colorless at shift values
# f Lambda_QCD (f = 2, 6), compared pairwise with A′ (f = 4, the default); f = 0 is arm B (shift off).
#
# The value is set without touching X-SCAPE: Colorless reads Lambda_QCD from the main XML (<Eloss><lambdaQCD>,
# 0.2) and shifts by 4 Lambda_QCD, and a re-hadronization job runs only Colorless, so rehadronize_colorless.py
# --main-xml with a copy of jetscape_main.xml at lambdaQCD = f/4 x 0.2 sets the shift to f x 0.2 GeV.
# Checked bitwise on one file: lambdaQCD 0.2 reproduces A′, lambdaQCD 0 reproduces B.
#
#   inputs  $LIQ_PROD/cps_scan/f{2,6}/{w7_9,w30_40}   (made by cps_scan/scan_cmds.txt, see README)
#   outputs results/liq_cps_<window>_F<f>vsAp.json, data/liq_cps_<window>_F<f>vsAp_events.npz
set -euo pipefail
L=${LIQ_PROD:-$HOME/prod/AuAu-RHIC_liqtest}
export HDF5_USE_FILE_LOCKING=FALSE
cd "$(dirname "$0")"
for w in ${WINDOWS:-w7_9 w30_40}; do
  if [ "$w" = w30_40 ]; then ap=$L/armA_rehad; else ap=$L/armA_low_rehad/$w; fi
  for f in ${FACTORS:-2 6}; do
    c=$L/cps_scan/f$f/$w
    [ -d "$c" ] || { echo "skip $w f$f: no $c"; continue; }
    echo "$w f=$f"
    python liq_cps_compare.py --arm-a "$ap" --arm-c "$c" --tag "${w}_F${f}vsAp" 2>/dev/null | tail -3
  done
done
