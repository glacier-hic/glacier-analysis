#!/bin/bash
# GB10 validation of the C++/CUDA path: hist_visc (CPU) and hist_visc_gpu on the grid check,
# hadronized with the production build and settings (as every earlier variant), analyzed with
# ref, ref_ideal, hist, hist_relax, hist_relax_ufix, ref_relax.
set -o pipefail
S="$(cd "$(dirname "$0")" && pwd)"                         # these scripts
HVS="$(cd "$S/../.." && pwd)"                               # validation/hydro_hist_vs_surface
G=${GRID_CHECK:-$HOME/prod/hydro/grid_check_AuAu_0_10}      # the grid-check production
NS=${OUT:-$G/ns_check}; D=$G/data; V=$NS/variants           # outputs, its data, the variants
export JS_EXAMPLE=${JS_EXAMPLE:-$HOME/Glacier/glacier/production}   # glacier's production tree
mkdir -p $V
O="--oversample 100 --n-frag 50 --correlated --keep-bits-p 12 --keep-bits-x 8"
ts() { TZ=America/New_York date +%H:%M:%S; }
mk() {  # variant-dir extra-args
  seq -w 1 10 | sed 's/^/00/' | xargs -P 4 -I{} env OMP_NUM_THREADS=5 \
    python $HVS/make_surfaces.py hist_visc $D/AuAu_0_10_jet_grid_{}_particlize.h5 \
    --out-dir $V/$1 --skip-complete $2 >> $NS/log_$1.txt 2>&1
}
echo "$(ts) surfaces hist_visc (CPU)"; mk hist_visc ""
echo "$(ts) surfaces hist_visc_gpu"; mk hist_visc_gpu "--viscous-gpu"
echo "$(ts) surfaces done: $(ls $V/hist_visc/*_particlize.h5 | wc -l) $(ls $V/hist_visc_gpu/*_particlize.h5 | wc -l)"
for v in hist_visc hist_visc_gpu; do
  echo "$(ts) hadronize $v"
  OMP_NUM_THREADS=5 python $JS_EXAMPLE/common/run_hadronize.py $V/$v -j 4 $O > $NS/log_hadronize_$v.txt 2>&1
  rc=$?; echo "$(ts) hadronize $v exit $rc"
done
echo "$(ts) analysis"
cd $HVS
python $S/analyze_base.py analyze.py --ref $D --variants-dir $V \
  --variants ref ref_ideal hist ref_no_shear hist_relax hist_relax_ufix ref_relax hist_visc hist_visc_gpu --no-surface \
  --out $NS/summary_hist_visc.npz > $NS/log_analyze_hist_visc.txt 2>&1
rc=$?; echo "$(ts) analysis exit $rc"
cd $NS
python $S/hadron_table.py summary_hist_visc.npz --base ref --variants hist hist_relax_ufix hist_visc hist_visc_gpu ref_relax > table_hist_visc_vs_ref.txt 2>&1
python $S/hadron_table.py summary_hist_visc.npz --base hist_relax_ufix --variants hist_visc hist_visc_gpu > table_hist_visc_vs_proto.txt 2>&1
python $S/hadron_table.py summary_hist_visc.npz --base hist_visc --variants hist_visc_gpu > table_gpu_vs_cpu.txt 2>&1
python $S/hadron_table.py summary_hist_visc.npz --base ref --variants hist_relax_ufix hist_visc hist_visc_gpu --leg jet > table_hist_visc_vs_ref_jet.txt 2>&1
echo "$(ts) DONE"
