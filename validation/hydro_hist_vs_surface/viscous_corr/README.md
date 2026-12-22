# Viscous corrections rebuilt from the stored hydro history

The study behind X-SCAPE's `HistoryViscous` (glacier-hic/X-SCAPE#15, MUSIC4GPU#32, glacier#33):
can π<sup>μν</sup> and Π be rebuilt from a hydro history that holds only e and the flow
velocity (an FNO prediction, or MUSIC's evolution on an output grid), so that iSS applies δf
again? Here are the final results, the comparison with MUSIC at the cell and the hadron level,
the checks of the released C++ and GPU code, and the scripts that produced them.

**Result.** On MUSIC's own evolution stored on the FNO training grid, the history's surface
with the rebuilt fields (`hist_visc`, the released code) gives iSS's hadrons within about 1 %
of iSS on MUSIC's own surface: yields within 0.6 %, ⟨p<sub>T</sub>⟩ within 0.4 %,
v₂{2} −1.0 ± 0.5 %, v₃{2} −0.1 ± 1.1 %, dN/dη within 1.3 % up to |η| = 3. Without them
(`hist`): protons −27 %, ⟨p<sub>T</sub>⟩ +6 to +12 %, v₂ +8 %, v₃ +24 %. v₄ is not resolved
with 100 events; the jet wake from the history stays about 11 % low (a surface effect, not δf).

![v_n(pT)](results/fig_vn_pT.png)

## Contents

| file | what |
|---|---|
| [`viscous_corr.ipynb`](viscous_corr.ipynb) | the final comparison (executed): dN/dη, identified dN/dp<sub>T</sub>, v₂{2}(p<sub>T</sub>), v₃{2}(p<sub>T</sub>), all variants against `ref`, the jet leg, the cell-level comparison with MUSIC, the checks; section 8: MUSIC against the FNO with the correction, both run from the strings, and their timing |
| `make_notebook.py` | writes the notebook from `results/` (`python make_notebook.py && jupyter nbconvert --to notebook --execute --inplace viscous_corr.ipynb`) |
| `results/summary_fno_vs_music.npz` | MUSIC against the FNO (U400_s2, `--viscous`), both from the strings: 200 paired events (section 8) |
| `results/timing_fno_vs_music.json`, `profile_music.json` | their timing, CPU defaults and all GPU options, MUSIC by stage, and the GPU-against-CPU hadron check (section 8.6) |
| `results/summary_hist_visc.npz` | `analyze.py`'s summary of the 100 events: per event and leg the hadron histograms of `ref`, `ref_ideal`, `ref_no_shear`, `ref_relax`, `hist`, `hist_relax`, `hist_relax_ufix`, `hist_visc`, `hist_visc_gpu` |
| `results/fig_*.png` | the notebook's figures |
| `results/table_hist_visc_vs_ref.txt` | **the final table**: `hist`, `hist_relax_ufix`, `hist_visc`, `hist_visc_gpu`, `ref_relax` against `ref`, background leg |
| `results/table_hist_visc_vs_ref_jet.txt` | the same for the jet leg |
| `results/table_nsbulk_vs_ref.txt`, `table_nsbulk_vs_ref_no_shear.txt` | Navier–Stokes Π only (`*_nsbulk`) and the δf decomposition (`ref_ideal`, `ref_no_shear`) |
| `results/table_relax_vs_ref.txt`, `table_relax_vs_ref_jet.txt`, `table_ufix_vs_ref.txt` | the prototype steps: relaxed π, Π (`hist_relax`, `ref_relax`), then the Milne interpolation (`hist_relax_ufix`) |
| `results/table_hist_visc_vs_proto.txt` | the released C++ path against the Python prototype |
| `results/table_gpu_vs_cpu.txt` | the GPU (CUDA) against the CPU |
| `results/cells_navier_stokes_vs_music.txt` | cell by cell on MUSIC's surface: Navier–Stokes π, Π from the history against MUSIC's |
| `results/cells_relaxed_vs_music.txt` | the same for the relaxed π, Π |
| `results/summary_superres.npz`, `table_superres_*.txt` | the super-resolution ceiling: `hist_visc` on MUSIC's history refined before the surface finder (V1–V5), against `ref` and against `hist_visc` |
| `results/summary_superres_fno.npz`, `table_fno_*.txt`, `spectra_fno.npz` | step 2a: zero-shot FNO super-resolution (U800_s2 on refined grids, F0–F4), background leg, against `ref`, against F0, and the power spectra of e against MUSIC |
| `results/summary_superres_modes.npz`, `table_modes_*.txt`, `spectra_modes.npz` | step 2c: the more-modes FNOs (U400M48T, U400M64T) and U400_s1 as F0 and F4, against `ref`, F4 against F0, and the power spectra |
| `scripts/` | the scripts and drivers (below) |

## Variants

All from the grid check `grid_check_AuAu_0_10` (2026-12-19): 100 events of 0–10 % Au+Au,
`run_prod_jet.py` on the FNO training grid (64×64×32, dx 0.3875 fm, Δη<sub>s</sub> 0.3125,
Δτ 0.1 fm/c) with MUSIC's own surfaces stored. Every variant is hadronized with the reference's
settings and seeds (`--oversample 100 --n-frag 50 --correlated --keep-bits-p 12 --keep-bits-x 8`),
so differences are event by event.

| variant | surface | π<sup>μν</sup>, Π | made by |
|---|---|---|---|
| `ref` | MUSIC's | MUSIC's | the production |
| `ref_ideal`, `ref_no_shear` | MUSIC's | 0; π = 0 | `../make_surfaces.py` |
| `hist` | found in the history (old lab-v<sub>z</sub> interpolation) | 0 | `../make_surfaces.py` |
| `ref_nsbulk`, `hist_nsbulk` | MUSIC's; the history's | π = 0, Π = −ζθ (Navier–Stokes) | `scripts/ns_variant.py` |
| `ref_relax`, `hist_relax` | MUSIC's; the history's | relaxed along the history (Python prototype) | `scripts/ns_variant.py` (`ns_relax.py`) |
| `hist_relax_ufix` | the history's, u<sup>μ</sup> in Milne components | relaxed (prototype) | `scripts/ufix_variant.py` |
| **`hist_visc`** | the history's, X-SCAPE with the Milne interpolation | **X-SCAPE `HistoryViscous`, C++ (CPU)** | `../make_surfaces.py hist_visc` |
| `hist_visc_gpu` | as `hist_visc` | the same on the GPU | `../make_surfaces.py hist_visc --viscous-gpu` |

## The method

MUSIC's relaxation equations integrated through the stored frames, from π = Π = 0 on the
first frame, with MUSIC's η/s(T) and ζ/s(T) (parametrization 3, read from the production's
XML):

    tau_Pi D Pi + Pi = -zeta theta - delta_PiPi tau_Pi Pi theta
    tau_pi D pi + pi = (2 eta + lambda_piPi tau_pi Pi) sigma - delta_pipi tau_pi pi theta

τ<sub>π</sub> = 5η/(e+P), τ<sub>Π</sub> = ζ/[14.55 (1/3 − c<sub>s</sub>²)²(e+P)] (both within
0.06–10 fm/c), δ<sub>ππ</sub> = 4/3, δ<sub>ΠΠ</sub> = 2/3, λ<sub>πΠ</sub> = 6/5. Gradients by
central differences with the Milne Christoffel terms, semi-Lagrangian advection with the
previous frame's velocity, exact exponential relaxation over each step; points below 100 MeV
are not evolved. Each surface cell gets the values interpolated to its position, π projected to
its u. Left out: τ<sub>ππ</sub>, φ<sub>7</sub>, λ<sub>Ππ</sub>, vorticity. The GLACIER site
describes it in *The physics*, section 14. `scripts/ns_relax.py` is the Python prototype;
X-SCAPE's `HistoryViscous` (C++, OpenMP) and MUSIC4GPU's `HistoryViscousGPU` (Metal, CUDA)
implement the same.

## Comparison with MUSIC

**Cell by cell** (`results/cells_*.txt`; on MUSIC's own surface cells, weighted with the
freeze-out volume, |η<sub>s</sub>| < 1):

| | MUSIC | Navier–Stokes from the history | relaxed along the history |
|---|---|---|---|
| Π/(e+P) | −0.052 | −0.051 (scale 1.05 for τ > 1 fm/c) | −0.051 |
| \|π\|/(e+P) | 0.039 | 0.058: 1.5× (3–10× before τ = 2 fm/c) | 0.038: scale 1.00, direction cos 0.997 |

The relaxed π differs from MUSIC's by 6–9 % per cell for τ > 6 fm/c, 15–20 % for τ = 2–6 fm/c.
Navier–Stokes is enough for Π (τ<sub>Π</sub> ≈ 0.2 fm/c at freeze-out) but not for π
(τ<sub>π</sub> ≈ 1.5 fm/c: the shear stress lags the fast early expansion).

**Hadrons**, shifts against `ref` in % (background leg, mid-rapidity; `results/table_*.txt`):

| | dN/dy p | ⟨p<sub>T</sub>⟩ π | v₂{2} | v₃{2} |
|---|---|---|---|---|
| `ref_ideal` | −27.8 | +12.8 | +12.0 ± 0.7 | +30.5 ± 2.5 |
| `hist` | −27.1 | +11.6 | +7.7 ± 0.6 | +23.6 ± 2.7 |
| `hist_nsbulk` | −0.1 | −2.5 | +8.9 ± 0.6 | +23.7 ± 2.0 |
| `ref_relax` | −0.5 | +0.3 | +1.0 ± 0.1 | +3.1 ± 0.4 |
| `hist_relax` (old interpolation) | +0.5 | −0.8 | −3.6 ± 0.5 | −4.8 ± 1.2 |
| **`hist_visc`** | **−0.6** | **−0.1** | **−1.0 ± 0.5** | **−0.1 ± 1.1** |

dN/dη of `hist_visc` against `ref`: 0.999 at η = 0, 0.987 at η = 3, 0.975 at η = 4 (the
history's grid ends at |η<sub>s</sub>| = 4.84). Jet leg: the same within 2 % (v₂ −2.0 ± 0.5 %).
Jet wake (ΔE at |η| < 1): `ref` 23.2 GeV, `ref_relax` 23.0 GeV, `hist_visc` 20.6 GeV.

## MUSIC against the FNO, both run from the strings (notebook section 8)

The full FNO route against MUSIC's: normal jobs from the same 3D MC-Glauber strings with the same
seeds (the same collisions and hard scatterings), MUSIC with its own surface and its real
π<sup>μν</sup>, Π (`run_prod_jet_single.py`, `AuAu_JS_tune_AA22_3d.xml`) against the FNO
**U400_s2** (four-velocity target, 400 training events) with the viscous terms rebuilt
(`run_fno_live.py --viscous`). Au+Au 0–10 %, jets at pTHat 30–40 GeV (MATTER + LBT, one hydro
leg, Colorless × 10), `--string-gpu`, 200 events, 100 iSS samples; M3 Max (MLX), 2026-12-20.

| FNO / MUSIC | |
|---|---|
| dN<sub>ch</sub>/dη, \|η\| < 0.5 (MUSIC 632) | 0.995 ± 0.001 |
| dN/dy π, K, p | −0.4, −0.4, −0.5 % (± 0.1–0.2) |
| ⟨p<sub>T</sub>⟩ π, K, p | −0.2, −0.3, −0.5 % |
| v₂{2}, v₃{2} | −2.7 ± 0.9 %, −3.3 ± 1.7 % (from p<sub>T</sub> < 0.6 GeV; v<sub>n</sub>(p<sub>T</sub>) above agree) |
| dN/dη at η = 2, 3, 4 | 0.989, 0.982, 0.966 (the FNO grid ends at \|η<sub>s</sub>\| = 4.84) |
| jet hadrons 1–4, 4–10, 10–40 GeV | 0.96 ± 0.02, 1.02 ± 0.04, 1.04 ± 0.10 |

Per-event multiplicities correlate at 0.99 between the routes. `scripts/run_fno_vs_music.sh`
runs both (environment: `GLACIER`, `FNO_RUN`, `OUT`), `scripts/fno_vs_music.py` writes
`results/summary_fno_vs_music.npz` (analyze.py's observables per event, the jets' charged
hadron spectrum, the FNO's per-stage times).

### Timing

**Two jobs side by side** (5 threads each, 10 of the 16 cores), 50 events per job, 100 iSS
samples, jets, seeds 101–102, the same events in every configuration. Seconds per event are the
job's wall time (start-up included) over its events; events per hour those of the two jobs
together. Not a production throughput (4–5 jobs on all cores): a common benchmark of every
speed-up is still to do.

| | s/event | events/h |
|---|---|---|
| MUSIC, `--string-gpu` (CPU defaults; the hydro on the GPU) | 5.48 | 1314 |
| MUSIC, `--string-gpu --surface-gpu` | 5.12 | 1406 |
| FNO `--viscous`, `--string-gpu` (CPU defaults) | 4.95 | 1452 |
| FNO `--viscous`, `--string-gpu --surface-gpu --viscous-gpu` | **3.96** | **1818** |

By stage, s/event (the FNO's from its files; MUSIC's from a profiling run with time-stamped
logs, 10-event jobs, events 2–10, the surface found inside MUSIC's hydro):

| | strings, init | hydro / FNO prediction | surface (viscous) | iSS | jets, Colorless, output |
|---|---|---|---|---|---|
| MUSIC | 0.08 | 3.69 | in the hydro | 0.43 | 0.26 + 0.16 (+ hand-off 0.13) |
| FNO, CPU defaults | 0.34 | 2.21 | 1.10 (0.62) | 0.27 | about 0.9 with start-up |
| FNO, all GPU options | 0.33 | 1.99 | 0.31 (0.11) | 0.28 | about 0.9 with start-up |

- With every GPU option the FNO route makes 1.29× MUSIC's events per hour (1.11× with the CPU
  defaults): MUSIC4GPU's hydro, on the GPU, is 3.7 s of a 4.7 s event; the FNO's prediction takes
  2.0–2.2 s with two jobs on the GPU (1.5–1.7 s alone).
- MUSIC's `--surface-gpu` saved 0.33 s per event in the 50-event jobs, 0.04 s in the profiling
  run; reruns of the same events differ by ±0.2 s: not resolved. The Mac slows over its
  first minutes under load: MUSIC's first jobs (seeds 101–102) went from 4.9 to 5.5 s per event
  over 50 events, the next ones (103–104, started warm) stayed flat at about 5.5 s, the FNO's
  (all run warm) flat too. Warm against warm (seeds 103–104, CPU defaults): MUSIC 5.86 s per
  event, the FNO 4.76 s, 1.23× instead of 1.11×. Configurations should be timed warmed up and
  interleaved.
- The GPU options give the same hadrons and surface cells per event as the CPU, for both routes.

`scripts/run_fno_vs_music_timing.sh` runs the GPU jobs, `scripts/run_profile_music.sh` the MUSIC
profile (`scripts/profile_music.py`), `scripts/timing_fno_vs_music.py` reads the drivers' logs and
the files (`results/timing_fno_vs_music.json`, `results/profile_music.json`).

## Super-resolution ceiling (step 1: MUSIC's own history, no FNO)

Would a smoother, finer field, which is what an FNO's zero-shot super-resolution gives
(band-limited, no Fourier content beyond the coarse grid's), close the remaining gaps of
`hist_visc`: v₂{2} −1.0 % and the jet wake ~11 % low? Here MUSIC's own history on the FNO grid
(dx 0.3875 fm, Δη 0.3125; MUSIC ran at 0.3 fm and 0.2) is refined before the surface finder
(`make_surfaces.py --upsample KX,KY,KETA --upsample-kind spectral|linear`, τ unchanged; refined
in e<sup>3/4</sup> and the Milne u<sup>x</sup>, u<sup>y</sup>, τu<sup>η</sup>, the U-FNOs'
quantities; spectral = DCT-II with zero padding, no wrap at the box edges). If refining MUSIC's own
coarse history spectrally does not help, FNO super-resolution will not either. All variants are
`hist_visc`, with the same seeds as `ref` (`--correlated`). 100 events (the grid check), background
leg, |η| < 1 for v<sub>n</sub>, mid-rapidity yields; wake dE = E(|η| < 1) of the jet leg minus its
background.

| variant | what | v₂{2} vs ref | wake dE vs ref | v₂{2} vs V0 | wake dE vs V0 | cells / leg | s / leg |
|---|---|---|---|---|---|---|---|
| V0 `hist_visc` | coarse grid (the baseline) | −1.04 ± 0.50 % | −11.0 ± 1.4 % | | | 0.56 M | 1.7 |
| V1 | coarse data, Cornelius lattice 0.19375 fm, 0.15625 | −0.39 ± 0.52 | −10.6 ± 1.4 | +0.66 ± 0.48 | +0.5 ± 0.9 | 2.35 M | 15 |
| V2 | linear 2,2,2 | +0.32 ± 0.50 | −9.6 ± 1.3 | +1.37 ± 0.39 | +1.6 ± 0.9 | 2.39 M | 14 |
| V3 | spectral 2,2,1 (x, y) | +0.18 ± 0.44 | −11.3 ± 1.4 | +1.23 ± 0.38 | −0.3 ± 1.0 | 1.57 M | 8 |
| V4 | spectral 1,1,2 (η) | −0.48 ± 0.47 | −7.3 ± 1.4 | +0.56 ± 0.43 | +4.2 ± 0.9 | 0.93 M | 4 |
| V5 | spectral 2,2,2 | +0.84 ± 0.52 | −5.9 ± 1.3 | +1.90 ± 0.44 | +5.7 ± 1.1 | 2.40 M | 14 |
| `ref` | MUSIC's surface | | (23.2 GeV) | +1.05 ± 0.51 | +12.4 ± 1.7 | 1.10 M | |

Errors are paired bootstraps over the events. The times are per leg on the GB10 with four jobs in
parallel (5 threads each, surface finder and viscous rebuild on the GPU), upsampling included;
V5 needs 11.5 GB per process.

- **v₂: closed by the transverse refinement, linear or spectral alike.** V0's −1.0 % goes to
  +0.2 to +0.8 % (V2, V3, V5; V5 −V0 = +1.9 ± 0.4 %); the jet leg's v₂ from −2.0 to −0.6 %. A finer
  Cornelius lattice on the coarse data (V1) gets about half of it.
- **The wake: about half of it, from the spectral refinement in η.** V5 brings the wake from
  20.6 to 21.8 GeV (MUSIC 23.2): +5.7 ± 1.1 % of the +12.4 % gap. η alone (V4) gives +4.2 %, the
  transverse plane alone (V3) nothing, linear 2,2,2 (V2) +1.6 %, the finer lattice (V1) +0.5 %.
  The rest, ~6 %, is not in the band-limited content of the coarse grid. δf is not the cause:
  `ref_ideal` (MUSIC's surface without δf) has the wake of `ref` within 0.5 ± 0.9 %.
- **Everything else stays within ~0.3 % of V0:** dN<sub>ch</sub>/dη, identified yields and
  ⟨p<sub>T</sub>⟩, v₃{2}. The forward dN/dη improves: at 3 < |η| < 4, −1.55 % (V0) → −0.79 % (V5),
  −0.94 % (V2).
- **For the FNO:** zero-shot super-resolution of a U-FNO trained on this grid can at best do what
  V5 does with MUSIC's own coarse fields: v₂ and about half of the wake deficit; the other half
  needs information the coarse grid does not carry (a finer training grid). This is the ceiling,
  without the model's own errors.

The build is glacier main 40c0e2d (X-SCAPE 4656992); `ref`, `ref_ideal` and `hist` were
re-hadronized with it. `ref_old`, the 12-19 hadrons of build 7e05490, equals `ref` exactly; the old
`hist` (`hist_old`) does not (the surface finder changed), so only same-build variants are compared.
Tables: `results/table_superres_vs_ref.txt` (all observables, also v<sub>n</sub> below and above
p<sub>T</sub> = 0.6 GeV, the η shape, cells and times), `results/table_superres_vs_V0.txt`,
`results/table_superres_hadrons_vs_ref{,_jet}.txt` (`hadron_table.py`); summary
`results/summary_superres.npz`. Driver: `scripts/run_superres.sh` (outputs in
`$GRID_CHECK/superres`), table: `scripts/superres_table.py`.

## Zero-shot FNO super-resolution (step 2a)

Does the FNO itself, run on a finer grid than it was trained on, do what V5 does with MUSIC's
fields? U800_s2 (n_modes 32, 32, 16, 16: |n| ≤ 16 of the 64 x, y points, ≤ 8 of the 32 η points)
predicts the background leg of the 100 grid-check events from MUSIC's first frame (τ = 0.5 fm/c),
refined spectrally to the finer grid, with `FnoPredictor(refine=(kx, ky, keta))` (glacier-ml-fno
PR #27: cell-centred grid with the same edges, the grid embedding shifted to match; τ unchanged).
Frames after the last with max e > e(T = 0.15 GeV), plus 3, are zero (MUSIC's convention to
within a frame). Each prediction then goes through `hist_visc` (`make_surfaces.py --bg-from
--legs bg`) and the same iSS seeds as `ref`. The FNO has no jet source, so there is no wake here.

| variant | what | dN<sub>ch</sub>/dη, \|η\| < 0.5 | 3 < \|η\| < 4 | ⟨p<sub>T</sub>⟩ π | dN/dy p | v₂{2} | v₃{2} | v₄{2} | cells | FNO s/ev | GPU GB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `hist_visc` | MUSIC, coarse | −0.15 ± 0.03 % | −1.55 | −0.10 | −0.60 | −1.04 ± 0.50 % | −0.1 ± 1.1 % | +1.8 ± 2.7 % | 0.55 M | | |
| V5 | MUSIC, spectral 2,2,2 | +0.08 ± 0.03 | −0.79 | +0.05 | −0.35 | +0.84 ± 0.52 | +1.1 ± 1.3 | +7.5 ± 2.2 | 2.39 M | | |
| F0 | FNO on its grid | −0.45 ± 0.12 | −1.78 | −0.15 | −0.59 | −1.77 ± 0.77 | +1.0 ± 1.6 | −0.5 ± 2.9 | 0.55 M | 2.1 | 10.1 |
| F1 | zero-shot 2,2,1 | −0.16 ± 0.13 | −1.55 | −0.03 | −0.25 | −1.21 ± 0.72 | +1.2 ± 1.4 | −1.1 ± 2.9 | 1.57 M | 9.4 | 36.7 |
| F2 | zero-shot 1,1,2 | −0.49 ± 0.12 | −1.38 | −0.15 | −0.72 | −1.54 ± 0.72 | +1.2 ± 1.4 | +0.5 ± 3.1 | 0.92 M | 4.2 | 19.0 |
| F3 | zero-shot 2,2,2 | −0.23 ± 0.12 | −1.13 | −0.05 | −0.38 | −1.51 ± 0.74 | +0.3 ± 1.3 | −1.0 ± 3.2 | 2.39 M | 40.6 | 72.3 |
| F4 | F0 refined spectrally 2,2,2 | −0.21 ± 0.12 | −1.07 | −0.03 | −0.42 | −1.54 ± 0.76 | −0.5 ± 1.5 | −1.2 ± 3.1 | 2.40 M | 2.1 | 10.1 |

Shifts against `ref` (MUSIC's surface, v₂{2} = 0.0292, v₄{2} = 0.0059), paired bootstraps over
the 100 events, background leg, v<sub>n</sub> at |η| < 1; the errors of the η bins, ⟨p<sub>T</sub>⟩
and dN/dy p are 0.12, 0.03 and 0.19 % for the FNO rows. FNO s/ev and GPU GB are the
prediction's wall time and peak CUDA memory per event on the GB10 (batch 1; F3's first event 61 s,
then ~35 s; F4 adds the refinement in the surface step, ~11 s).

- **Zero-shot is spectral interpolation of the coarse prediction.** The power the model puts
  beyond its training grid is 1e-7 to 1e-6 of the total; F3 and F4 agree in every observable
  (F3 − F4 within 0.1 % in the yields, 0.03 % in v₂), and the spectra of F1–F3 match F4's band by
  band within 2 %. F3 costs 19× the GPU time and 7× the memory of F0; F4 does the same refinement
  in the surface step for +11 s per event.
- **Refining the FNO's fields helps the yields and the forward dN/dη, not v₂.** Against F0, F3
  and F4 raise dN<sub>ch</sub>/dη by 0.2 % and at 3 < |η| < 4 by 0.7 % (−1.78 → −1.1 %, MUSIC's V5
  −0.8 %): the mid-rapidity gain from x, y (F1), the forward one from both. v₂{2} moves by +0.27 ± 0.42 % (F3) and +0.24 ± 0.39 % (F4), where
  refining MUSIC's coarse fields gave +1.90 ± 0.44 % (V5 − V0); V5 − F0 is +2.7 ± 0.9 %. v₃ and v₄
  stay within their errors (±1.5 %, ±3 %).
- **The spectra:** against MUSIC refined the same way (M5), the FNO's transverse power at
  17 ≤ |n| ≤ 31 is 70, 59 and 25 % of MUSIC's at τ = 0.6, 1.6, 3.6 fm/c (9–16: 98, 98, 91 %);
  in η the band 9 ≤ |n| ≤ 15 is 3.5× MUSIC's at τ = 0.6 and 0.8–0.86× later (5–8: 0.94, 0.89,
  0.95). Mode numbers count on the same box, so a mode is the same k on every grid. That
  refinement gives v₂ for MUSIC and not for the FNO is consistent with the v₂ gain needing the
  fine transverse structure the FNO's truncated modes (|n| ≤ 16) do not carry; the more-modes arms
  (glacier-ml-fno branch `more-modes`, step 2b) test that: step 2c below.

Tables: `results/table_fno_superres.txt` (against `ref`, with absolute values, cells, times),
`results/table_fno_vs_F0.txt`, `results/table_fno_vs_ref_bg.txt` (`hadron_table.py`),
`results/table_fno_spectra.txt` (band ratios over M5; the last band is the fraction of the total
power), `results/spectra_fno.npz`; summary `results/summary_superres_fno.npz`. Driver:
`scripts/run_superres_fno.sh` (predictions `scripts/superres_fno_predict.py` into
`$GRID_CHECK/superres/fno_pred/F0..F3`, 205 GB; spectra `scripts/superres_fno_spectra.py`).

## More Fourier modes, refined (step 2c)

Does refining the FNO's fields raise v₂ once the FNO carries more of the short-wavelength power?
The same 100 backgrounds as step 2a, predicted from their τ = 0.5 fm/c frame by the glacier-ml-fno
`larger_check` arms U400M48T_s1 (n_modes 48, 48, 24, 16, Tucker rank 0.15, 168 M parameters) and
U400M64T_s1 (64, 64, 32, 16, Tucker 0.15, 410 M), both trained on the U400 data, and by U400_s1
(32, 32, 16, 16, dense, 302 M) as the same-data baseline; each as F0 (the training grid) and F4
(F0 refined spectrally 2,2,2 in the surface step), then `hist_visc` on the background leg with
`ref`'s seeds. Zero-shot variants are left out (step 2a: F3 ≈ F4). GLACIER main 9b6f392
(X-SCAPE 4656992), GB10, 2026-12-22.

| | v₂{2} F4 − F0 | v₂{2} F0 vs `ref` | v₂{2} F4 vs `ref` | power 17 ≤ \|n\| ≤ 31 / M5, τ = 0.6, 1.6, 3.6 fm/c |
|---|---|---|---|---|
| MUSIC (V5 − `hist_visc`) | **+1.90 ± 0.44 %** | −1.04 ± 0.50 % | +0.84 ± 0.52 % | 1 (M) |
| U800_s2 (step 2a) | +0.24 ± 0.39 | −1.77 ± 0.77 | −1.54 ± 0.76 | 0.70, 0.59, 0.25 |
| U400_s1 | +0.36 ± 0.50 | −2.90 ± 0.94 | −2.55 ± 1.00 | 0.78, 0.54, 0.30 |
| U400M48T_s1 | −0.57 ± 0.51 | −1.50 ± 1.36 | −2.06 ± 1.39 | 0.96, 0.80, 0.53 |
| U400M64T_s1 | +0.57 ± 0.46 | −1.01 ± 0.84 | −0.45 ± 0.77 | 0.96, 0.81, 0.51 |

Paired bootstraps over the 100 events, background leg, v<sub>n</sub> at |η| < 1; power is the
transverse power of e in the band against MUSIC refined the same way (M5).

- **No mode count brings back the refinement's v₂.** Refining the predictions moves v₂{2} by
  −0.6 to +0.6 % (±0.5), against +1.9 ± 0.4 % for MUSIC's coarse fields. The more-modes arms
  restore much of the power near the grid scale (0.5–0.96 of MUSIC's at 17 ≤ |n| ≤ 31, against
  0.25–0.78 with 32 modes), but not the structure that raises v₂ when refined.
- **The yields' refinement shift is geometric:** F4 − F0 is +0.23 to +0.28 % in dN<sub>ch</sub>/dη
  and +0.11 to +0.15 % in ⟨p<sub>T</sub>⟩ π for every model and for MUSIC alike.
- M64T is the closest to `ref` in v₂ (F4 −0.45 ± 0.77 %), within the errors and the seed spread of
  the U400 seeds (step 2b). M48T has 13× MUSIC's η power at 9 ≤ |n| ≤ 15 at τ = 0.6 fm/c, the
  excess seen on its test set.

Tables: `results/table_modes_superres.txt` (against `ref`, absolute values, cells, times; with
step 1's and 2a's variants), `results/table_modes_refine_shift.txt` (F4 against F0, V5 against
`hist_visc`, `hadron_table.py --base`), `results/table_modes_vs_ref_bg.txt`,
`results/table_modes_spectra.txt` (band ratios over M5), `results/spectra_modes.npz`; summary
`results/summary_superres_modes.npz`. Driver: `scripts/run_superres_modes.sh` (after
`run_superres.sh` and `run_superres_fno.sh`, same `OUT`; `ARMS`, `RUNS_ROOT`; predictions into
`$GRID_CHECK/superres/fno_pred/<arm>_F0`).

## Checks of the released code

| check | result |
|---|---|
| X-SCAPE unit test `history_viscous` | Bjorken flow reaches the Navier–Stokes limits within 3 %; relaxation lags; the switches; Cartesian histories refused; GPU = CPU |
| X-SCAPE unit test `evolution_milne_velocity` | Bjorken flow at rest in Milne components between grid points; `get()` and `GetInterpolated()` agree |
| C++ against the prototype, per cell (one event, MUSIC's 1.05 M cells) | 1e-6 without the temperature cut; 0.2 % (Π), 0.8 % (π) with T<sub>cut</sub> = 0.10 GeV |
| C++ against the prototype, hadrons (`table_hist_visc_vs_proto.txt`) | < 0.01 % in every observable |
| GPU against CPU, per cell | 1.2e-6 (π), 8e-7 (Π), Metal and CUDA |
| GPU against CPU, hadrons (`table_gpu_vs_cpu.txt`) | 0.00 % |
| the FNO route, `run_fno_live.py --viscous` / `--viscous-gpu` (MV_s2 live, GB10) | runs end to end; the hadron files record the setting; +4 % hadrons per sample against ideal |

Time per surface (GB10): 0.5 s on 5 CPU threads, 0.07–0.14 s on the GPU; M3 Max 0.6 s and
0.08–0.13 s (Metal).

## Reproducing

In an environment with pyglacier (glacier at or after `a72c6e3`) and a grid-check production
(`run_prod_jet.py --write-particlize both` on the FNO grid, its reference hadrons and the
`hist`/`ref_ideal` variants of `../run_study.sh`). The drivers take `GRID_CHECK` (the
production, default `~/prod/hydro/grid_check_AuAu_0_10`), `OUT` (default `$GRID_CHECK/ns_check`)
and `JS_EXAMPLE` (glacier's `production/`):

| driver | step |
|---|---|
| `scripts/run_ns_cellcheck.sh` | Navier–Stokes π, Π against MUSIC's cells (`ns_cellcheck.py`, `ns_summary.py`) |
| `scripts/run_relax_check.sh` | relaxed π, Π against MUSIC's cells (`ns_relax.py`, `ns_summary.py`) |
| `scripts/run_ns_bulk.sh` | `ref_no_shear`, `ref_nsbulk`, `hist_nsbulk`: surfaces, hadrons, summary |
| `scripts/run_relax_had.sh` | `ref_relax`, `hist_relax` |
| `scripts/run_ufix.sh` | `hist_relax_ufix` |
| `scripts/run_hist_visc.sh` | `hist_visc`, `hist_visc_gpu` with the released code, the final summary and tables |
| `scripts/run_superres.sh` | the super-resolution ceiling: `ref`, `ref_ideal`, `hist` re-hadronized, `hist_visc` V0–V5 (`--upsample`, `--lattice`), summary and tables (`superres_table.py`); `FILES="0001"` for one file first, `OUT` default `$GRID_CHECK/superres` |
| `scripts/run_superres_fno.sh` | zero-shot FNO super-resolution F0–F4 after `run_superres.sh` (same `OUT`): FNO predictions of the background leg (`superres_fno_predict.py`, `FNO_RUN` default U800_s2, `FNO_PY` a glacier-ml-fno with `FnoPredictor(refine=...)`), `hist_visc` surfaces, hadrons, summary, tables, spectra (`superres_fno_spectra.py`) |
| `scripts/run_superres_modes.sh` | step 2c after `run_superres_fno.sh` (same `OUT`): F0 and F4 for the more-modes arms and U400_s1 (`ARMS`, default `U400:U400_s1 M48T:U400M48T_s1 M64T:U400M64T_s1`, `RUNS_ROOT` glacier-ml-fno `runs/larger_check`), surfaces, hadrons, summary, tables, spectra |

`scripts/hadron_table.py` makes the tables from a summary, `scripts/analyze_base.py` runs
`../analyze.py` with the hadron files read at their stored decay level (a pyglacier decayer
issue with 12-bit-rounded Σ⁰ masses, 2026-12-19; ratios unaffected), `scripts/gpu_vs_cpu.py`
compares the GPU with the CPU on one event and times both. Only `hist_visc` is needed to use
the correction; the other drivers reproduce the path to it. The per-cell outputs
(`ns_*_bg.npz`, `relax_*_bg.npz`, ~200 MB per file) and the variants' hadron files (100 GB)
are not kept here.
