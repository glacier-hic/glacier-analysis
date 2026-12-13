# liquefier_cps — does Colorless's close-pair shift suppress the high-pT hadrons?

**Model results, not vetted.** In central Au+Au with AA22 Matter + LBT, Colorless gets hundreds of soft final
partons, and its close-pair shift (CPS: two partons with |Δp| < 0.8 GeV, the one with the larger |p_z| gets
±0.8 GeV in p_z) fires hundreds of times per event and adds about two thirds of the energy it hadronizes.
arXiv:2204.01163 App. C.1 says the CPS "does not affect the hard partons … no effect on the single hadron
spectrum". This test checks that, first in p̂T 30–40 GeV, then in 7–9, 9–11, 11–15 and 15–20 GeV, with the
PP19 p+p reference as the vacuum yardstick:

| arm | driver | medium response | what Colorless gets |
|---|---|---|---|
| **A** | `run_prod_jet_single.py` | none (recoils + holes) | every positive final parton, and the holes (negative hadrons) |
| **C** | `run_prod_jet.py --hadrons-only` | liquefier (2 GeV, fluid frame) + MUSIC_2 | the few partons the liquefier leaves; the CPS hardly fires |

Both arms use the same energy loss (in MUSIC_1, no back-reaction), so the leading partons should agree. If the
hadrons above ~10 GeV agree as well, App. C.1 holds; if C has more, the shift suppresses them in A.
Arms A′, B and D re-hadronize stored partons offline: A′ is A's with the shift on (control), B A's with
`<close_pair_shift>0`, D C's with the shift off. The conclusions are in the notebook's final Reading.

**Pairing.** The same seed gives the same medium (Ncoll, b) and hard process (p̂T, initiators) in both drivers,
so events with the same (job seed, event) are compared pairwise; LBT's random numbers diverge after that.

## Production (GLACIER, `production/prod_jet`, build `build_gpu`)

Common: `--user-xml ../config/AuAu_JS_tune_AA22_3d.xml --pthat-bins 30-40 --parton-ymax 1 --parton-y-mode any
--n-frag 10 --decay-level base --eta-max 1.5 --no-x --hadron-keep-bits-p 12 --seed-registry none`, the
JetHadronization block of `config/hadronize.xml` (identical in both drivers; checked in the files).

```bash
OMP_NUM_THREADS=4 MUSIC_CUDA_SYNC=block ./run_jobs.sh --driver jet -j 5 --mps --stagger 15 --campaign liqA \
    20 500 4100101 ~/prod/AuAu-RHIC_liqtest/armA --reuse 10 --no-bulk-hadrons $COMMON
OMP_NUM_THREADS=4 MUSIC_CUDA_SYNC=block ./run_jobs.sh -j 5 --mps --stagger 15 --campaign liqC \
    10 500 4100101 ~/prod/AuAu-RHIC_liqtest/armC_fix --hadrons-only --jets-per-bin 10 --oversample 50 \
    --correlated --keep-primaries 0 $COMMON
```

Builds: arm A ran on glacier-1.2.0-RC @ bdefd25 (iSS fdf50d3; arm A does not run iSS), arm C on @ 8d8e44f with iSS 986900d (glacier-hic/iSS#1: SMASH-list decays whose float daughter masses did not fit in the mother killed the first arm C attempt with exit(1); that attempt's partial files are in `armC/`, not used). The X-SCAPE code the arms share is the same.

Arm A: 10,000 events (500 hydro events, reuse 10). Arm C: 5,000 events, seeds 4100101–4100110, each paired with
arm A's events of the same seed.

## Files

| file | what |
|---|---|
| `liq_cps_compare.py --arm-a DIR --arm-c DIR [--tag T]` | the comparison → `results/liq_cps[_T].json`, `data/liq_cps[_T]_events.npz` (per event) |
| `liquefier_cps.ipynb` | draws the JSON (`LIQ_CPS_TAG` chooses `results/liq_cps_<TAG>.json` for sections 1–4; the stored outputs are from `LIQ_CPS_TAG=round1`, A against C's first 2,500 events); sections 5–7 read the per-pair and per-window files and `liq_cps_pp_ref.json` |

What `liq_cps_compare.py` computes, per event (fragmentations averaged per event first):

* **partons** (`partons/` of the jet file): the leading final parton (pstat ≥ 0; all y and |y| < 1; in C also
  with the liquefied partons, pstat −11); the counts and energies of positive, hole and liquefied partons; the
  CPS firings replayed with `ColorlessHadronization.cc`'s loop on the positive partons in stored order and the
  energy they add (an estimate: Colorless's own order and its beam remnants are not stored).
* **hadrons** (`jet_frag`, |η| < 1, decay level `auto` → `standard`): dN/(dp_T dη) of the positive charged
  hadrons and of all hadrons (|pid| > 100: no π⁰ at the standard level; `--decay-to pi0_stable` keeps them),
  A's hole hadrons, the leading charged hadron per fragmentation, the yields above 5 and 10 GeV.
* **C/A** over all events (independent errors) and on the paired events (errors from the per-event covariance).

C's wake (`bulk_jet` − `bulk_bg`) and jets are not used yet.

## Test (10 events each, seed 4100001, `--tag test10`)

The two drivers' 10-event test files (`~/prod/AuAu-RHIC_liqtest/{single_test,twoleg_test}`, arm C there with 30
oversamples and positions): A replays 802 ± 188 CPS firings per event adding 366 GeV (68 % of what Colorless
hadronizes), C 0.1; the leading partons agree (19.5 ± 2.0 against 19.9 ± 2.4 GeV), as do the charged hadrons
above 10 GeV (0.31 per event in both). Too few events to say more.

## Low p̂T windows (7–9, 9–11, 11–15, 15–20 GeV)

2,000 events per window and arm (20 jobs × 100, hydro reused 10 times), seeds 42*w*0101–42*w*0120 in A and C;
A′ and B re-hadronize arm A's partons (shift on / off), D re-hadronizes arm C's (shift off). Outputs in
`~/prod/AuAu-RHIC_liqtest/{armA_low,armA_low_rehad,armB_low,armC_low,armD_low}/w*`.

    bash run_windows.sh [PAIR ...]          # ApvsA BvsAp CvsAp DvsC, per window (w30_40 = the first window again)
    -> results/liq_cps_<window>_<pair>.json, data/liq_cps_<window>_<pair>_events.npz

`liq_cps_compare.py` also writes the leading charged hadron's z = pT/p̂T and the yields above z = 0.3, 0.5
(section 6 of the notebook). At low p̂T the liquefier takes the quenched leading parton itself in a large fraction
of C's events (40 % at 7–9 GeV); its hadrons are then only in C's wake, which this comparison does not read.

## The p+p reference (section 7 of the notebook)

PP19, the R_AA validation's p+p reference (`../README.md`), re-hadronized with Colorless and 10 fragmentations,
shift on and off (`~/prod/AuAu-RHIC_runs/rehad/PP19/{cl_shift,cl_noshift}`, env `PP19_REHAD`). The Au+Au arms'
cut (either of the two hardest partons at |y| < 1) is applied afterwards, and the Au+Au windows are rebuilt from
the PP19 windows with σ_gen / N_gen weights. Also counted at parton level (positive partons, |η| < 1, above
z p̂T) in p+p and in the Au+Au arms A′ and C (env `LIQ_PROD`), as the vacuum-fragmentation yardstick.

    python pp_z_ref.py                      # about a minute -> results/liq_cps_pp_ref.json

## The strings Colorless builds (section 8 of the notebook)

`string_chain.py` rebuilds `ColorlessHadronization.cc`'s colour chains from the stored partons (quarks paired by
smallest ΔR, unpaired quarks tied to a beam remnant at p_z = ±√s/6, gluons attached to the nearest string and
chained by nearest ΔR), replays the close-pair shift after the colours, and counts what PYTHIA will see: the
leading parton's string segment (mass, neighbour Δy), neighbours below `FragmentationSystems:mJoin` (0.3 GeV,
joined), strings below `HadronLevel:mStringMin` (ministrings: one or two hadrons), and the leading parton's hard
partner (ΔR < 0.4, p_T > max(2 GeV, 0.1 p_T,lead)): whether it is its colour neighbour. Arms A′, B, C and p+p
(PP19, only in the PP19 windows 7–9, 9–11, 30–40 GeV); no PYTHIA is run, the yields come from the jet files.

    python string_chain.py w7_9 w30_40      # about 1.5 min -> results/liq_cps_string_chain.json

## The shift's value (section 9 of the notebook)

AA22's 4 Λ_QCD (0.8 GeV) against 0 (arm B), 2 and 6 Λ_QCD, on arm A's partons (7–9 and 30–40 GeV). No X-SCAPE
change is needed: Colorless reads Λ_QCD from the main XML (`<Eloss><lambdaQCD>`, 0.2) and shifts by 4 Λ_QCD, and a
re-hadronization job runs only Colorless, so `rehadronize_colorless.py --main-xml` with a copy of
`jetscape_main.xml` at `lambdaQCD` 0.1 / 0.3 gives 2 / 6 Λ_QCD (`~/prod/AuAu-RHIC_liqtest/refs/jetscape_main_lqcd*.xml`;
checked bitwise on one file: 0.2 reproduces A′, 0 reproduces B). Shifting the stored partons beforehand and
hadronizing with the shift off does not reproduce A′ (`cps_preshift.py`, kept as that negative check): Colorless
builds its colour chains before the shift.

    # re-hadronization: ~/prod/AuAu-RHIC_liqtest/cps_scan/scan_cmds.txt (80 jobs, about a minute on 8 cores)
    bash run_cps_scan.sh                    # -> results/liq_cps_<window>_F{2,6}vsAp.json
    python string_chain.py w7_9 w30_40 --scan 2,6
