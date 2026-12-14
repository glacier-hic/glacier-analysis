# README_pthat — p̂T windows and event counts for a dijet production for CMS HIN-25-012

2026-12-13. The question: how many Pb+Pb 0–30 % dijet events with the wake (two-stage, ≥ 40
oversamples; first planned on the particlize route, now hadrons only in the job, section 5) does a model comparison with CMS's η-separated
dijet wake ([arXiv:2602.19431](https://arxiv.org/abs/2602.19431), HEPData ins3123406;
[`PLAN_dijet_deta_wake.md`](https://github.com/glacier-hic/glacier/blob/main/docs/notes/Plans/PLAN_dijet_deta_wake.md) Phase C) need,
to match CMS's statistical errors, and which p̂T windows give that at the lowest cost?
**Estimates from a vacuum PYTHIA sample with stand-ins for quenching and background, not a
Pb+Pb pilot. Model results, not vetted.**

**In short.**
- **The target:** about **1,500–2,100 effective dijets per gap class**. These are dijets after the
  window and N_coll weights; the 1.5–2.0 class almost always sets N. With 40 oversamples a model
  dijet is worth ~10 real ones, because the oversamples average away the hadron counting noise.
- **30–40 % of the selected dijets come from p̂T < 130 GeV.** Initial-state radiation kicks a
  jet above p̂T on a steep spectrum. So the windows must start at **60–80 GeV**, where only
  0.1–2 % of the events pass jet1 > 130 GeV. A lower edge at 130 GeV would look ~4× cheaper,
  but it drops a third of the sample. The scan therefore requires the windows to keep ≥ 99 %
  (or 97.5 %) of every class's selected cross section.
- **With today's options:** ~**120k–170k events**. For example
  `--pthat-bins 80-90,90-100,100-115,115-140,140-600` with equal events per window needs ~118k
  and keeps 98 % of the dijets.
- **With a cut on the leading parton's p_T after ISR/MPI**, applied before shower and hydro as
  `--parton-ymax` is: ~**55k–100k**. The cut is `--parton-ptmin` (GLACIER 1.2.0, X-SCAPE's
  `<partonPtMin>`, glacier-hic/X-SCAPE#2). At 110 GeV it loses 1.2 % of the selected dijets, and
  `--pthat-bins 60-100,100-115,115-130,130-150,150-600` needs **~77k**; at 115 GeV,
  `60-105,105-125,125-150,150-600` needs **~65k**.
- **For consideration: a parton rapidity cut in the `any` mode** (section 5). jet1 must have
  \|η\| < 1.0, so `--parton-ymax 1.2 --parton-y-mode any` together with `--parton-ptmin 115`
  loses no further dijets and needs **~55k** (15 % fewer), but the sample then serves only
  selections with a central jet.
- **Equal or optimal events per window differ by 3–5 %** for the good layouts. The usual
  `--jets-per-bin` layout is fine: 5 windows × `--jets-per-bin 5` = 25 events per background.
- **Time** (RTX box, an estimated 500–600 dijet events/h): ~77k events ≈ 5–6 days, or ~3 with
  the GB10 also running. ~120k–170k events ≈ 8–14 days.

## 1. The measurement (2602.19431)

| | CMS HIN-25-012 |
|---|---|
| data | Pb+Pb 2018, 0.66 nb⁻¹, 0–30 / 30–50 / 50–80 %; pp 2017, 299 pb⁻¹; √s_NN = 5.02 TeV |
| trigger | calorimeter jet > 80 GeV, fully efficient for jets > 130 GeV |
| jets | anti-k_T R = 0.4, particle flow, constituent subtraction, JES-corrected; thresholds on detector-level p_T (no JER unfolding: the observable is insensitive to it) |
| dijet | jet1 p_T > 130 GeV, \|η\| < 1.0; jet2 p_T > 50 GeV, \|η\| < 2.0; Δφ > 5π/6 |
| gap classes | \|Δη_jet1,jet2\| < 0.5 (R_sym); 0.5–1.0, 1.0–1.5, 1.5–2.0 (R_asym) |
| tracks | 1–2 and 2–4 GeV, \|η\| < 2.4, efficiency-corrected, per dijet; η_jet1 > η_jet2 by reflection |
| acceptance | mixed events: jet1 with the tracks of 30 other dijet events, vertex within 0.5 cm, centrality within 0.5 % |
| signal | near side \|Δφ\| < π/2 on Δη; the level in 1.5 < Δη < 2.5 subtracted from R_sym and R_asym apart; R_asym − R_sym in −2.4 < Δη < −0.6, then Pb+Pb − pp; Fig. 3 the sum of the 10 bins |
| systematics (per bin) | residual UE level 0.01–0.04 (largest), tracking 5 % (Pb+Pb), small/large-gap mismatch 0–0.025, pair acceptance 0–0.01 |
| models shown | PYTHIA (flat), HYBRID (fully incoherent; overpredicts the 1–2 GeV dip and the bump near 0), CoLBT-hydro (0–10 % only; overpredicts both) |

**CMS's statistical errors** (`cms25012.py` on `runs/hepdata/HEPData-ins3123406-v1-yaml`, 0–30 %,
per 0.2 bin, the mean over the 10 signal bins):

| | stat / bin | syst / bin | integral −2.4…−0.6 (stat) |
|---|---|---|---|
| 1–2 GeV, 0.5–1.0 | ±0.057 | ±0.035 | −0.73 ± 0.18 |
| 1–2 GeV, 1.0–1.5 | ±0.060 | ±0.036 | −1.29 ± 0.19 |
| 1–2 GeV, 1.5–2.0 | ±0.068 | ±0.049 | −1.88 ± 0.22 |
| 2–4 GeV, 1.0–1.5 | ±0.026 | ±0.033 | −0.76 ± 0.08 |

pp: ±0.001 per bin (negligible). Stat and syst per bin are about equal, so matching CMS's stat
is enough for the comparison.

## 2. The target: effective dijets per class

- **The noise per event** comes from the Z proxy (Z as jet1, `deta.py`'s R4 line). On c00 + c01,
  with the centrality-matched mixed event (`--mix-classes 10`), the experiment-like path F (all 40
  oversamples) has **13 per effective Z per 0.2 bin** in the model's per-unit-Δy convention
  ([`ANA_Deta.md`](ANA_Deta.md), the 27 → 13 of the matched mixing). In CMS's convention (per 0.2
  bin, `cms25012.NORMS["per-bin"]`) that is **2.6**.
- **Target** = (2.6 / CMS stat)²: 2,080 / 1,880 / 1,460 effective dijets for 0.5–1.0 / 1.0–1.5 /
  1.5–2.0 (`window_layout_dijet.TARGET`). 2–4 GeV needs about the same, if its noise is ~0.45×
  that at 1–2 GeV (lower density; not measured).
- **CMS's units, checked two ways.** The record gives no unit; Table 4 is the plain sum of
  Table 3, so `cms25012.py` reads Tables 1–3 per 0.2 bin. Two independent estimates agree:
  - **Poisson noise of a real dijet:** ~300 charged particles per unit η at 1–2 GeV in 0–30 %,
    half on the near side, so ~30 per 0.2 bin. That gives √30 ≈ 5.5, ≈ 9 with the tracking
    efficiency (~70 %) and the R_sym and sideband subtractions.
  - **CMS's dijet count from the luminosity:** 0.66 nb⁻¹ × 7.7 b gives 1.5 × 10⁹ events in
    0–30 %. Multiply by ⟨T_AA⟩ ≈ 15 mb⁻¹, a pp leading-jet cross section of ~30 nb (> 130 GeV,
    \|η\| < 1) and R_AA ≈ 0.5: ~3 × 10⁵ jet1's, ~70 % with a jet2, ~15–18 % in the 1.0–1.5
    class, so **~3–4 × 10⁴ dijets**.
  - **Per 0.2 bin**, CMS's ±0.060 needs (9 / 0.06)² ≈ 2 × 10⁴ dijets: consistent. **Per unit Δη**,
    it would need ~5 × 10⁵: 15× more than CMS has.
- **Why 1,900 effective model dijets match ~3 × 10⁴ real ones:**
  - One oversample (the strict path O) is ~3× noisier than F, ≈ 8 per bin in CMS's units, about
    a real dijet's 9.
  - The 40 oversamples remove most of the counting noise. The medium's and the jet's
    fluctuations stay, so the gain is ~10× rather than 40×.
  - Correlated sampling plays no part here. It only helps the truth path T (wake = `bulk_jet` −
    `bulk_bg`), which needs ~20× fewer events again.
  - More oversamples offline (the particlize route) gain little: 100 instead of 40 lower the
    noise by an estimated ~7 % (≈ 13 % fewer events).

**What "40 oversamples" means: three hadron sets, two settings.** From `pyglacier/hadronize.py`
(`--help`, docstring) and the pools of `../zjet/zjet_mixing.py`:

| hadron set | content | setting | Z campaigns (and these targets) |
|---|---|---|---|
| `bulk_jet` | background + wake (iSS on the jet leg's surface) | `--oversample N` | 40 |
| `bulk_bg` | background alone (iSS on the background leg's surface) | the same `--oversample N` (`--oversample-bg` could change it, but not with `--correlated`) | 40 |
| `jet_frag` | the jet's fragments (Colorless on the stored partons) | `--n-frag M`, **default 10** | 40 |

- **Pairing:** sample k of an event is `bulk_jet` sample k plus fragmentation **k mod n_frag**.
  With `--correlated`, `bulk_bg` sample k shares sample k's random numbers, so `bulk_jet −
  bulk_bg` is analysed sample by sample.
- **The experiment-like path F** is the full event, `bulk_jet + jet_frag`, averaged over its
  samples. **`bulk_bg` does not enter it**; the mixed event comes from the pooled full-event
  densities. So F's noise (13 per effective Z, the targets above) holds for `--oversample 40
  --n-frag 40`. `bulk_bg`'s oversamples matter only for the truth path T and the bulk B
  (`bulk_jet − bulk_bg`).
- **For the dijet production** (in the job, or `hadronize.py` on the particlize route):
  `--oversample N --n-frag N --correlated` with N ≥ 40, **`--n-frag` equal to `--oversample`**. With fewer fragmentations
  each one is reused for several bulk samples: e.g. 50 / 10 (the GB10's December two-stage run)
  reuses each 5 times, and the fragments' noise falls only as √10. That matters more for dijets
  than for the Z: jet1's own fragments sit on the near side, next to the signal region.

## 3. The method

**The sample** (`pthat_vacuum.py`): PYTHIA 8 at 5.02 TeV, HardQCD:all, default tune (Monash).
- ISR and MPI are on. **FSR is off**, as in the production: MATTER showers the partons PythiaGun
  hands over, and PythiaGun has `<FSR_on>0</FSR_on>`. The jets come from the unshowered partons
  plus ISR and MPI, hadronized.
- Stored per event: p̂T; the two hardest status-62 partons (p_T, y, after ISR/MPI: what
  `<partonYMax>` cuts on); and the 4 hardest anti-k_T R = 0.4 jets of all visible particles in
  \|η\| < 3.
- 15 windows 60–80 … 400–600 GeV: 30k events per window below 100 GeV, 12k above; 234k in all,
  ~3 min on 15 cores. The window cross sections come from Pythia's `sigmaGen`.
- A first sample with FSR on (13 windows 40–600, 12k each, no status-62 partons) is kept in
  `runs/dijet_pthat/data/vacuum_fsr/`. Its 60–80 window has only 2 selected events, which carry
  1.2 % of the selected cross section, so its lower edge is noise. Use it for the no-filter
  comparison only.

**Pb+Pb stand-ins** (`window_layout_dijet.py`):
- **Quenching:** each jet's p_T × (1 − δ), δ ~ Gamma(shape 2) with mean δ̄, cut at 0.9.
  δ̄ = 0.11 is about what a jet R_AA of ~0.55 means on a spectrum ∝ p_T^−6. The scan covers
  0–0.2.
- **Background fluctuations after ρA:** a Gaussian of σ_bg = 10 GeV (CMS's σ_RC is 8.1 GeV at
  R = 0.3; × 4/3 for the area). The scan covers 0–10.
- **Cuts:** the jets re-sorted, the two hardest in \|η\| < 2 are jet1 and jet2; CMS's cuts and
  classes.
- **Centrality weights:** N_eff × 0.848, the 0–30 % N_coll weights' factor of
  `../zjet/test/window_layout.py`.

**The layouts.** As `window_layout.py` does, every event carries its p̂T, so a window [a, b) has
σ = Σ of its events' weights and a passing fraction f per class. For N events in K windows:

| allocation | N_eff of a class |
|---|---|
| equal per window (`--jets-per-bin`) | 0.848 (Σ σ_k f_k)² / (K Σ σ_k² f_k) × N |
| optimal per window (as `../AuAu-RHIC/pthat_alloc.py`; equal cost per event, n_k ∝ σ_k √f_k) | 0.848 (Σ σ_k f_k)² / (Σ σ_k √f_k)² × N |

- N is the largest target / N_eff over the three classes (the binding class is printed).
- The scan runs over 3–6 windows with edges on the grid 60, 80, 90, 100, 105 … 130, 140, 150,
  160, 180, 200, 230, 260, 300, 400, 600.
- **Generator-level pre-filters** happen before shower and hydro, so a rejected event costs
  nothing; the window σ is × the kept fraction.
  - Rapidity: \|y\| < Y on both hardest partons (`--parton-ymax Y --parton-y-mode both`), on the
    hardest (`leading`) or on either of the two (`any`): the fifth field of `--scenario`.
  - **p_T: the hardest status-62 parton above p_T,min.** These partons already carry the ISR kick
    that lifts a jet above p̂T, so the cut rejects most low-p̂T events that will never make jet1
    > 130 GeV.
- **No bias:** windows and filters together keep ≥ `--complete` (0.99 or 0.975) of every class's
  selected σ. Without this condition the scan puts the lower edge at 130 GeV (~42k events) and
  drops 33 % of the selected dijets: N_eff counts only the sample's own precision, not what the
  layout leaves out.

## 4. Results (δ̄ = 0.11, σ_bg = 10 GeV unless stated)

**Where the selected dijets come from** (any class, equal events of the sample):

| p̂T window (GeV) | 60–80 | 80–90 | 90–100 | 100–110 | 110–120 | 120–130 | 130–140 | 140–160 | 160–180 | 180–200 | 200–300 | 300–600 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| events passing | 0.03 % | 0.4 % | 1.4 % | 3.0 % | 6.1 % | 12.5 % | 22 % | 33 % | 43 % | 46 % | 49–57 % | 64–75 % |
| share of the selected σ | 1.5 % | 3.2 % | 5.8 % | 7.2 % | 8.7 % | 11.0 % | 12.4 % | 20.7 % | 12.6 % | 6.8 % | 9.0 % | 1.2 % |
| events kept by p_T,parton > 110 | 2.2 % | 12.6 % | 26.9 % | 59.6 % | 95.5 % | 99.2 % | 100 % | … | | | | |

The 60–80 GeV share rests on 9 selected events of 30k; 80–90 on 124. Class shares: < 0.5:
29–31 %, 0.5–1.0: 30 %, 1.0–1.5: 24–25 %, 1.5–2.0: 16 %. A parton rapidity cut on both partons
(\|y\| < 2.2–2.5, mode `both`) loses 2–3 % of the selected dijets and gains little, so the table
below has none; the `any` mode is the better choice (section 5).

**The best layouts** (`python window_layout_dijet.py --complete 0.975`; N = events for all three
targets, equal events per window unless "optimal"):

| pre-filter | lost to the filter | layout (`--pthat-bins`) | N | selected σ kept |
|---|---|---|---|---|
| none, keep ≥ 99 % | – | 60-80,80-90,90-100,100-115,115-140,140-600 | **~170k** | 100 % |
| none | – | 80-90,90-100,100-115,115-140,140-600 | **~118k** (optimal n_k 114k) | 98.0 % |
| p_T,parton > 100 | 0.8 % | 80-100,100-120,120-140,140-600 | ~89k | 97.8 % |
| p_T,parton > 100, keep ≥ 99 % | 0.8 % | 60-90,90-105,105-125,125-150,150-600 | ~100k | 99.2 % |
| **p_T,parton > 110** | 1.2 % | **60-100,100-115,115-130,130-150,150-600** | **~77k** | 98.8 % |
| p_T,parton > 115 | 1.6 % | 60-105,105-125,125-150,150-600 | ~65k | 98.4 % |
| p_T,parton > 120 | 2.4 % | 60-105,105-125,125-150,150-600 | ~56k | 97.6 % |

**Sensitivity to the stand-ins** (p_T,parton > 110, 5 equal windows 60-100,100-115,115-130,130-150,150-600):

| δ̄, σ_bg | N | lost to the filter |
|---|---|---|
| 0, 0 (vacuum) | ~59k | 1.7 % |
| 0.11, 10 | ~77k | 1.2 % |
| 0.2, 10 | ~100k | 1.0 % |

Without the filter the vacuum case needs ~160k events for full completeness, and δ̄ = 0.2 needs
~215k–260k.

**Reading the numbers.**
- **The 1.5–2.0 class binds** (16 % of the dijets, CMS's ±0.068). For the 1.0–1.5 class alone
  N is ~15–25 % lower.
- **The optimal n_k** puts few events into the lowest window: 4k–8k of 77k with the filter, n_k
  in the printout. That needs a separate set of jobs per window group. Equal windows cost 2–5 %
  more in the layouts of the table, but ~20 % more in the 80-90,90-100,… layout with the parton
  cut (the cut makes the low windows' σ small, so they need fewer events than an equal share).
- **`--parton-ptmin`** (GLACIER 1.2.0) is the analogue of PythiaGun's `<partonYMax>` (regenerate
  before any shower or hydro, cross section × kept / tried), on the hardest handed-over parton's
  p_T: X-SCAPE's `<partonPtMin>`, recorded per window as `--parton-ymax` is. A 4,000-event vacuum
  test at 115 GeV kept 4.2 % of 60–105 and 72 % of 105–125, as the sample predicts (4.15 %, 73.5 %).
  With an older GLACIER, use the "none" rows.

## 5. For consideration: the campaign and the parton rapidity cut

Added 2026-12-13, after `--parton-ptmin` went into GLACIER 1.2.0. Same sample and stand-ins
(δ̄ = 0.11, σ_bg = 10 GeV), `--complete 0.975`.

**CMS's η cuts are jet1 \|η\| < 1.0 and jet2 \|η\| < 2.0** (2602.19431, p. 3); the \|η\| < 2.4 is
the tracks'. The paper gives full trigger efficiency and the best JER as the reason. Probably
also: jet1 is the reference of Δη_ch,jet1, and a central jet1 keeps the signal region (−2.4 to
−0.6) and the sideband (1.5 to 2.5) mostly inside the tracker (not stated by CMS).

**The parton y cut, on top of `--parton-ptmin 115`**, layout 60-105,105-125,125-150,150-600, equal
events per window:

| y cut (`--parton-ymax`, `--parton-y-mode`) | N | dijets lost (worst class) |
|---|---|---|
| none | 65.1k | 1.6 % |
| `both`, \|y\| < 2.5 | 59.2k | 3.6 % |
| `both`, \|y\| < 2.0 | 48.7k | 6.5 % |
| `leading`, \|y\| < 2.0 | 58.2k | 1.6 % |
| `leading`, \|y\| < 1.8 | 56.2k | 2.8 % |
| `any`, \|y\| < 1.3 | 57.3k | 1.6 % |
| **`any`, \|y\| < 1.2** | **55.2k** | 1.6 % |
| `any`, \|y\| < 1.1 | 52.7k | 1.6 % |
| `any`, \|y\| < 1.0 | 50.0k | 1.7 % |
| `any`, \|y\| < 0.9 | 48.1k | 6.0 % |

- **`both` is the wrong mode here:** jet2 may sit at \|η\| < 2, and its parton often further out.
  **`any`** fits: jet1 (\|η\| < 1) comes from one of the two hardest partons.
- `any`, \|y\| < 1.2 saves 15 % in every scenario: vacuum 49.7k → 41.9k, δ̄ = 0.2 86.5k → 73.9k.
  The four windows stay the best equal layout with the cut (`--windows 4`).
- **Why 1.2 and not 1.0:** the loss jumps at 0.9, and this sample has FSR off, so its jets follow
  the partons closely. In production MATTER showers them and the medium broadens them, which
  moves the jet axis further from the parton's y. The margin of 0.2 costs ~10 % more events
  than 1.0. The pilot checks it: the files record the partons' y per event, so jet1's η − parton
  y comes out directly.
- **The price:** a sample with the y cut serves only selections with a central jet. With
  `--parton-ptmin` alone it also serves other dijet selections with jets out to \|η\| ≈ 2 (as long
  as jet1 > ~130 GeV); the pT cut ties the sample to this selection less than the y cut does.

**The campaign, as considered** (estimates, not vetted):

| | pT cut only | pT and y cut |
|---|---|---|
| options | `--pthat-bins 60-105,105-125,125-150,150-600 --parton-ptmin 115` | the same, plus `--parton-ymax 1.2 --parton-y-mode any` |
| events per window (equal) | 16.3k | 13.8k |
| events (nominal; vacuum … δ̄ = 0.2) | ~65k (50k … 87k) | ~55k (42k … 74k) |
| RTX box alone / with the GB10 | ~4.5–5.5 / ~3 days | ~4–4.5 / ~2.5 days |
| Lambda 2× A6000 ($2.18/h, ~1,200 events/h) | ~54 h, ~$120 | ~46 h, ~$100 |
| disk, hadrons only (~5.3 MB/event) | ~345 GB | ~290 GB |
| disk, particlize files (~130–170 MB/event) | 8.5–11 TB | 7–9 TB |

- `--jets-per-bin 10`: 40 jet events per background (4 windows × 10).
- **Hadrons only, in the job** (changed 2026-12-13; before, the plan was the particlize route
  with `hadronize.py --oversample 40 --n-frag 40 --correlated` offline): `--oversample 40
  --n-frag 40 --correlated --eta-max 2.6 --no-x --hadron-keep-bits-p 12 --hadron-keep-bits-x 8
  --keep-primaries 0`. Particlize files for the whole campaign would take 7–11 TB. If wanted, a
  particlize subset of 2–5k events, with the same seeds and `--file-uuid`, keeps re-hadronization
  open.
- The optimal split per window is within 0.2 % of equal for this layout.
- Stages: a pilot of ~1,000 events per window first (section 6, last item), then the main run,
  topped up per window with more seeds if the pilot asks for it.
- **The ptmin = 110 alternative:** `60-100,100-115,115-130,130-150,150-600`, ~77k without a y cut,
  loses 1.2 % instead of 1.6 %.

**Measured on the GB10** (2026-12-13; Pb+Pb 0–30 %, `b_max` 8.57, 2 jobs × 12 events, the
hadrons-only options above):

- 16.0 / 17.9 s per event in steady state, ~424 events/h together at ~83 % GPU (~7 GB10
  GPU-seconds per event); the first event of a background 41 / 50 s.
- CPU 22–29 core-seconds per event; peak memory 11.9 / 12.9 GB per job.
- Disk 4.6 MB/event (N_coll 811) and 6.4 MB/event (N_coll 1300), ~5.3 MB/event on average.
- Particlize only (8 events, N_coll 589): 11.5 s per event; 126 MB per event for the jet surfaces
  plus ~3 MB per event for the background's (124 MB per background, 40 events each).
- The other machines are scaled from this, not measured: the GB10's GPU is ~1.75× slower than an
  RTX 3090, and an A6000 about as fast as a 3090. A 1-hour test on the target machine comes
  before the campaign.
- Lambda: no egress fees; the root disk is lost when the instance is terminated, so the files
  go out (`upload_follow.py`) while the run goes on.

## 6. Caveats

- **Vacuum PYTHIA, not MATTER/LBT in the medium:**
  - the quenching is a p_T scaling with a Gamma spread, and the background a Gaussian (real
    δp_T has non-Gaussian upward tails, which feed more low-p̂T events across 130 GeV);
  - the jets come from unshowered partons, not MATTER's vacuum shower.
- **The noise per dijet is the Z proxy's.** Jet1's own fragments, wake and medium-induced
  radiation sit on the near side in real dijets and add noise; the selection bias (surface
  jet1, gluon-rich jets) changes the signal per event. Expect up to ×1.5–2 either way. The 13
  per effective Z is quoted from `ANA_Deta.md`, not read from the c00 + c01 `deta_summary` on
  rhicML: N scales with its square.
- **The units of CMS's tables:** per 0.2 bin, checked twice above but not stated by CMS. If they
  were per unit Δη, N would be 25× larger.
- **The low windows are thin:** 9 selected events in 60–80 GeV and 124 in 80–90, so the "keep ≥
  99 %" lower edge is uncertain by a window.
- **Before a production:** a Pb+Pb pilot of a few thousand dijet events in the chosen windows,
  through the map step and `deta.py`'s R4, then `pthat_alloc.py`'s method on its per-event rows,
  replaces these estimates.

## 7. Use

```bash
cd analysis/dijet
python pthat_vacuum.py                        # ~3 min, 15 processes -> ../runs/dijet_pthat/data/vacuum_nofsr
python window_layout_dijet.py                 # the scenarios above, keep >= 99 %   (seconds)
python window_layout_dijet.py --complete 0.975
python window_layout_dijet.py --scenario 0.11,10,,110 --eval 60-100,100-115,115-130,130-150,150-600
python window_layout_dijet.py --complete 0.975 --windows 4 --scenario 0.11,10,1.2,115,any --eval 60-105,105-125,125-150,150-600
python window_layout_dijet.py --help          # targets, Kish factor, numbers of windows
```

`--scenario dbar,sigma_bg[,ymax[,ptmin[,ymode]]]`, ymode `both` (default), `leading` or `any`;
`--eval` takes edges on the grid. The samples
(`runs/dijet_pthat/data/vacuum_{nofsr,fsr}/w_*.npz`, 34 and 23 MB) are git-ignored with `runs/`.

**Related tools:**
- [`../zjet/test/window_layout.py`](../zjet/test/window_layout.py): the same reweighting for the
  Z selections, equal events per window.
- [`../AuAu-RHIC/pthat_alloc.py`](../AuAu-RHIC/pthat_alloc.py) with `pthat_pilot.py`: events per
  window from a Pb+Pb or Au+Au pilot against the data's errors per R_AA bin, as a convex program.
