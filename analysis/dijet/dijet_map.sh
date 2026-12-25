#!/usr/bin/env bash
# dijet_map.py on every finished file of the Pb+Pb campaign (WPB) and of its p+p (WPP), then bulk_lab.py -> results/.
#   WPB=<folder> WPP=<folder> NP=<processes> ./dijet_map.sh        Restart: the same command (existing maps are kept).
# It may run next to the production (small NP) and again at the end; ~5 min of one core per Pb+Pb file, ~1 GB each.
HERE=$(cd "$(dirname "$0")" && pwd); export HERE OUT=${OUT:-$HERE/results}
WPB=${WPB:-$HOME/prod_test/PbPb_0_30_dijet}; WPP=${WPP:-$HOME/prod_test/pp_5020_dijet}; NP=${NP:-12}
export OMP_NUM_THREADS=1; mkdir -p "$OUT/maps/PbPb" "$OUT/maps/pp"
one() {   # <PbPb|pp> <the file's .json> [--pp]
  s=${2%.json}; o=$OUT/maps/$1/$(basename "$s"); [ -f "$o.npz" ] && return
  nice -n 19 python "$HERE/dijet_map.py" "$o.tmp.npz" "$s" $3 > "$o.log" 2>&1 && mv "$o.tmp.npz" "$o.npz" && rm "$o.log" || echo "failed: $o.log"
}
export -f one; shopt -s nullglob
PB=("$WPB"/gpu?/*_c01_*.json); PP=("$WPP"/pp_5020_dijet_*.json)
printf '%s\n' "${PB[@]}" | xargs -r -P "$NP" -I{} bash -c 'one PbPb {}'
printf '%s\n' "${PP[@]}" | xargs -r -P "$NP" -I{} bash -c 'one pp {} --pp'
[ ${#PB[@]} -gt 0 ] && python "$HERE/bulk_lab.py" "$OUT/bulk_lab.npz" "${PB[@]%.json}" -j "$NP"
echo "maps: $(ls "$OUT/maps/PbPb" | grep -c 'npz$') of ${#PB[@]} Pb+Pb files, $(ls "$OUT/maps/pp" | grep -c 'npz$') of ${#PP[@]} p+p files"
