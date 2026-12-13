#!/usr/bin/env bash
# The liquefier/CPS comparisons in the low pTHat windows, one liq_cps_compare.py run per window and pair:
#   ApvsA  A (no liquefier) vs A' (A's partons re-hadronized, shift on)     -> the re-hadronization control
#   BvsAp  A' vs B (A's partons re-hadronized, shift off)                   -> the shift itself
#   CvsAp  A' vs C (liquefier + MUSIC_2, shift on)                          -> the liquefier
#   DvsC   C vs D (C's partons re-hadronized, shift off)                    -> the shift after the liquefier
# w30_40 is the first window (arm A 10,000 events, arm C round 1 = seeds 4100101-05), rerun for the z observables.
# Results: results/liq_cps_<window>_<pair>.json.  A pair whose inputs are missing is skipped.
#   [WINDOWS="w7_9 ..."] bash run_windows.sh [PAIR ...]      (default: all windows, all four pairs)
set -u
cd "$(dirname "$0")"
L=${LIQ_PROD:-$HOME/prod/AuAu-RHIC_liqtest}
export HDF5_USE_FILE_LOCKING=FALSE
PAIRS=${*:-ApvsA BvsAp CvsAp DvsC}
has() { if [ -d "$1" ]; then ls "$1"/*_hadrons_jet_frag.h5 >/dev/null 2>&1; else compgen -G "$1" >/dev/null; fi; }
for w in ${WINDOWS:-w7_9 w9_11 w11_15 w15_20 w30_40}; do
  if [ $w = w30_40 ]; then
    A="$L/armA"; Ap="$L/armA_rehad"; B="$L/armB"; D="$L/armD"
    C="$L/armC_fix/AuAu_0_10_jet_liqC_seed410010[1-5]_hadrons_*.h5"
  else
    A="$L/armA_low/$w"; Ap="$L/armA_low_rehad/$w"; B="$L/armB_low/$w"; C="$L/armC_low/$w"; D="$L/armD_low/$w"
  fi
  for p in $PAIRS; do
    case $p in
      ApvsA) a=$A;  c=$Ap ;;
      BvsAp) a=$Ap; c=$B ;;
      CvsAp) a=$Ap; c=$C ;;
      DvsC)  a=$C;  c=$D ;;
      *) echo "unknown pair $p"; exit 2 ;;
    esac
    if ! has "$a" || ! has "$c"; then
      echo "$w $p: inputs missing, skipped"; continue
    fi
    echo "$w $p"
    python liq_cps_compare.py --arm-a "$a" --arm-c "$c" --tag "${w}_$p" 2>&1 | grep -E '^(A|C|paired|wrote)'
  done
done
