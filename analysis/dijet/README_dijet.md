# README_dijet — CMS HIN-25-012 with real dijets, step by step

The η-separated dijet–hadron analysis of CMS HIN-25-012
([arXiv:2602.19431](https://arxiv.org/abs/2602.19431), HEPData ins3123406) on a two-stage Pb+Pb
0–30 % dijet campaign and its p+p reference. The same analysis with a Z as jet1 is in
[ANA_Deta.md](ANA_Deta.md), the choice of the p̂T windows in [README_pthat.md](README_pthat.md).

**Results are not public yet:** the notebook, the maps and the figures stay in `results/`
(git-ignored).

## The files

| file | what |
|---|---|
| `production/dijet_campaign_eta4p6.sh`, `production/grid_PbPb_eta4p6.yaml` | the Pb+Pb campaign: 65,280 events, 2 GPUs, MUSIC box \|η_s\| < 4.6 |
| `production/dijet_wake_delta.sh` | more events with the same settings on an NCSA Delta A40 node (SLURM, container); only its dry run is tested |
| `production/dijet_pp.sh` | the p+p reference: 100,000 events, CPU only |
| `../jetcorr/jetfile.py` | one file's jets and decayed charged tracks, once and kept (shared, nothing dijet specific) |
| `../jetcorr/jetres.py` | CMS's jet energy resolution, for smearing the jets (shared) |
| `dijet_map.py` | the map step for one file: the dijets from its jets, and the tracks around them |
| `bulk_lab.py` | every background's lab η density, for the mixed events of the bulk |
| `dijet_map.sh` | all three on all files → `results/` |
| `dijet_deta.py` | the final step: mixed events, sideband, R_asym − R_sym, errors |
| `cms25012.py`, `../jetcorr/deta_asym.py` | CMS's tables; the classes and the observable (shared with the Z+jet analysis) |

## The selection

| | |
|---|---|
| jets | anti-k_T R = 0.4, ρA subtracted, or by constituent as CMS (`--subtraction cs`, below); jet1 and jet2 the two hardest in \|η\| < 2 |
| jet1, jet2 | p_T > 130 GeV, \|η\| < 1; p_T > 50 GeV, \|η\| < 2; Δφ > 5π/6 |
| gap classes | \|Δη(jet1, jet2)\| < 0.5 (R_sym); 0.5–1, 1–1.5, 1.5–2 (R_asym); reflected so that η_jet1 > η_jet2 |
| tracks | charged, 1–2 and 2–4 GeV, \|η\| < 2.4, near side of jet1 (\|Δφ\| < π/2) |
| acceptance | mixed events within 10 classes of N_coll (CMS: 0.5 % of centrality) |
| level | the mean at 1.5 < Δη < 2.5 subtracted per class |
| signal | −2.4 < Δη < −0.6: CMS's 10 bins of 0.2 |
| centrality | 0–30 % as an impact parameter cut, b < 8.57 fm |

There are no detector effects. Each of the 40 oversamples of an event is analysed as its own event;
the errors are a jackknife over the hydro backgrounds, which 40 events share. `dijet_deta.py`'s
docstring lists the contents (full event, wake + fragments, wake, no wake, bulk) and what their
mixed events are made of.

CMS's tables name no unit. `dijet_deta.CONV` has both readings: per 0.2 bin, and per unit Δη and
radian.

## Run it

In GLACIER's environment (`conda activate js_fno`), from this folder. The productions need a
GLACIER checkout (`GLACIER=<folder>`); the campaign ran with 1.4.0 (`cb0c009f`).

```bash
export WPB=<folder for the Pb+Pb files> WPP=<folder for the p+p files>
W=$WPB ./production/dijet_campaign_eta4p6.sh     # ~9 h on 2 x RTX 3090; DRY=1 prints the jobs
W=$WPP ./production/dijet_pp.sh                  # ~20 min with 14 processes
NP=12 ./dijet_map.sh                             # -> results/jets/, tracks/, maps/ and bulk_lab.npz
OUT=results/hepdata bash ../zjet/get_hepdata.sh 25012
python dijet_deta.py results/maps/PbPb/*.npz --bulk results/bulk_lab.npz
python dijet_deta.py results/maps/pp/*.npz --mix 1
```

Every step can be repeated and keeps what is finished; `dijet_map.sh` can also run next to the
campaign.

**Two steps.** Finding the jets takes nearly all of the time, about 20 min of one core per Pb+Pb file (3,200 full
events), so it is done once: `jetcorr/jetfile.py` keeps every sample's jets above 30 GeV with both
subtractions, those of the fragments alone, and the charged tracks of 1–4 GeV. Other cuts, classes or the other subtraction then
take seconds per file. A new pass is needed for another radius, other settings of the constituent
subtraction, or jets below 30 GeV.

**Decays.** The productions store π⁰, η, Σ⁰ and K⁰ undecayed. `jetfile.py` decays them when it reads the files, with
the same decays as GLACIER's readers (`--decay-to auto`; stable are species with cτ > 10 mm). Every later step works
from its files, which record the level. `DECAY=stored ./dijet_map.sh` leaves the hadrons as stored, into another `OUT`.

**Cut-off events.** If an event's freeze-out surface reaches the edge of MUSIC's grid, MUSIC stops there and its hadrons
are wrong. `jetfile.py` and `dijet_map.py` leave these events out, as GLACIER's readers do (`pyglacier.hadrons_h5.cut_off`,
newer than GLACIER 1.4.0), and all other events on such a background. `dijet_deta.py` prints how many there were.

**Constituent subtraction.** CMS subtracts the jets' background by constituent. It is an option of
the shared jet finder, `../jetcorr/jetmap.py` (`Clusterer(fj, R, cs=CS())`), so any analysis can use
it; ρA is the default. ρA corrects only a jet's p_T: its axis is the pseudorapidity of the jet with the bulk still in it,
which the bulk's mass moves outwards (next paragraph). Constituent subtraction takes p_T, axis and mass from what remains
of the jet's particles.

```bash
SET=PbPb_cs MAPARGS="--subtraction cs" NP=12 ./dijet_map.sh  # -> results/maps/PbPb_cs/, from the same jets
```

The paper does not give its settings. The defaults are those of CMSSW's heavy-ion jets
(`akCs4PFJets`: jet by jet, exponent α = 2, no distance limit, mass term included); `jetfile.py`'s
`--cs-alpha` and `--cs-dmax` vary them. ρ and ρ_m stay this package's (k_T median in a strip of rapidity, ghost area
0.01), taken at each ghost's rapidity; CMSSW has its own estimate and ghost area 0.005.
`tests/test_constituent_subtraction.py` compares with fastjet-contrib's `ConstituentSubtractor`.

**Jet1's axis.** Δη is taken from jet1's pseudorapidity, as CMS does. For a jet with mass that lies further out than its
rapidity, where its particles are. `--axis y` takes the rapidity instead (cuts, gap classes and reflection stay in
pseudorapidity), to see what this does near Δη = 0:

```bash
SET=PbPb_cs_y MAPARGS="--subtraction cs --axis y" PPSET=pp_y PPARGS="--axis y" NP=12 ./dijet_map.sh
```

**Mixed events.** `dijet_deta.mixed_events` moves the bulk's density to jet1's exact axis: a lab bin is shared between the two
Δη bins it overlaps. `deta_asym.mixed_event` moves it by whole bins, which rounds the axis to 0.1. With axes that end at
|η| = 1, that leaves a false slope in the bulk (`tests/test_dijet_deta.py::test_no_false_slope`).

**Jet energy resolution.** CMS cuts on the measured jet p_T and does not unfold its resolution. `--jer` smears every jet's
p_T before the cuts (off by default), from the same jet files:

```bash
SET=PbPb_cs_jer MAPARGS="--subtraction cs --jer PbPb" PPSET=pp_jer PPARGS="--jer pp" NP=12 ./dijet_map.sh
```

`pp` and `PbPb` are CMS's published C and S (arXiv:1711.09738, Table 1; made for R = 0.3). The noise term N is left
out for Pb+Pb: it stands for the bulk's fluctuations, which jets found in the full event have already. Other values:
`--jer C S [N]`. The campaign keeps only events with a parton above 115 GeV, so softer jets that would be
smeared above the cut are missing.

**Seeds.** The campaign draws a random seed per job, recorded in every file and in the output
folder's `seeds_used.tsv`. A new run is therefore a new, statistically independent sample. The p+p
seeds are fixed: they repeat the hard events and the showers, while the fragmentation draws new
seeds in every file.

## `results/`

`results/` holds everything the notebook reads, so the folder can be copied to another clone
without the hadron files:

| in `results/` | what |
|---|---|
| `dijet_wake_cms.ipynb`, `make_dijet_notebook.py` | the notebook, and the script that writes and runs it |
| `maps/PbPb/`, `maps/pp/`, `bulk_lab.npz` | `dijet_map.sh`'s output (~85 MB) |
| `jets/`, `tracks/` | the jet and track files (~1.5 and ~21 GB); the notebook does not need them |
| `hepdata/HEPData-ins3123406-v1-yaml/` | CMS's record |
| `SETTINGS.txt`, `seeds_used.tsv` | the campaign's versions and seeds |

The notebook imports `dijet_deta.py` and `cms25012.py` from the folder above it: keep it in
`analysis/dijet/results/`.
