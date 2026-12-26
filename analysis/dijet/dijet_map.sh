#!/usr/bin/env bash
# Every finished file of the Pb+Pb campaign (WPB) and of its p+p (WPP) -> results/: the jets and tracks (../jetcorr/jetfile.py),
# from them the dijets' maps (dijet_map.py), and bulk_lab.py.
#   WPB=<folder> WPP=<folder> NP=<processes> ./dijet_map.sh        Restart: the same command (existing files are kept).
#   SET=PbPb_cs MAPARGS="--subtraction cs" ./dijet_map.sh     other options of dijet_map.py for the Pb+Pb, into maps/PbPb_cs
#   PPSET=pp_jer PPARGS="--jer pp" ./dijet_map.sh             the same for the p+p, into maps/pp_jer
# It may run next to the production (small NP) and again at the end.  The jets take ~20 min of one core per Pb+Pb file (once,
# for every SET), the rest seconds; ~1 GB of memory each.  DECAY=stored: hadrons as stored (default: decayed when read).
HERE=$(cd "$(dirname "$0")" && pwd); export HERE OUT=${OUT:-$HERE/results}
WPB=${WPB:-$HOME/prod_test/PbPb_0_30_dijet}; WPP=${WPP:-$HOME/prod_test/pp_5020_dijet}; NP=${NP:-12}
export SET=${SET:-PbPb} MAPARGS=${MAPARGS:-} PPSET=${PPSET:-pp} PPARGS=${PPARGS:-} DECAY=${DECAY:-auto}
[ "$SET" = PbPb ] && [ -n "$MAPARGS" ] && { echo "MAPARGS needs its own SET=<folder>"; exit 1; }
[ "$PPSET" = pp ] && [ -n "$PPARGS" ] && { echo "PPARGS needs its own PPSET=<folder>"; exit 1; }
export OMP_NUM_THREADS=1; mkdir -p "$OUT/jets/PbPb" "$OUT/jets/pp" "$OUT/tracks/PbPb" "$OUT/tracks/pp" "$OUT/maps/$SET" "$OUT/maps/$PPSET"
make() {   # <script> <the output without .npz> <arguments>
  [ -f "$2.npz" ] && return
  nice -n 19 python "$HERE/$1" "$2.tmp.npz" "${@:3}" > "$2.log" 2>&1 && mv "$2.tmp.npz" "$2.npz" && rm "$2.log" || echo "failed: $2.log"
}
jets() { s=${2%.json}; b=$(basename "$s"); make ../jetcorr/jetfile.py "$OUT/jets/$1/$b" "$s" --tracks "$OUT/tracks/$1/$b.npz" --decay-to "$DECAY" ${@:3}; }              # <PbPb|pp> <the file's .json> [options]
maps() { s=${3%.json}; b=$(basename "$s"); make dijet_map.py "$OUT/maps/$2/$b" "$s" "$OUT/jets/$1/$b.npz" "$OUT/tracks/$1/$b.npz" ${@:4}; }   # <PbPb|pp> <the maps' folder> <.json> [options]
export -f make jets maps; shopt -s nullglob
PB=("$WPB"/gpu?/*_c01_*.json); PP=("$WPP"/pp_5020_dijet_*.json)
printf '%s\n' "${PP[@]}" | xargs -r -P "$NP" -I{} bash -c 'jets pp {} --pp && maps pp $PPSET {} $PPARGS'
printf '%s\n' "${PB[@]}" | xargs -r -P "$NP" -I{} bash -c 'jets PbPb {} && maps PbPb $SET {} $MAPARGS'
[ ${#PB[@]} -gt 0 ] && [ ! -f "$OUT/bulk_lab.npz" -o "$SET" = PbPb ] && python "$HERE/bulk_lab.py" "$OUT/bulk_lab.npz" "$OUT"/tracks/PbPb/*_c01_*[0-9].npz -j "$NP"
count() { ls "$OUT/$1" | grep 'npz$' | grep -vc 'tmp.npz$'; }
echo "Pb+Pb: ${#PB[@]} files, $(count jets/PbPb) with jets, $(count "maps/$SET") maps; p+p: ${#PP[@]} files, $(count jets/pp) with jets, $(count "maps/$PPSET") maps"
