# glacier-analysis (glacier-analysis): notes for AI coding assistants

This repository holds the physics analyses of the
[GLACIER](https://github.com/glacier-hic/glacier) productions (GPU-accelerated X-SCAPE
heavy-ion simulations): R<sub>AA</sub>, the jet wake, Z+jet, bulk and flow, O+O and Pb+Pb, their
notebooks, the C++ ROOT readers and the Rivet analyses. The analyses only **read** production
files, through GLACIER's readers (the Python package `pyglacier`), so they need no X-SCAPE
and no GPU. The user is usually a physicist who wants to analyse a production, or to write an
analysis of their own, not to develop X-SCAPE.

The full documentation is the website, <https://glacier-hic.github.io/glacier/>. Its index
for language models is <https://glacier-hic.github.io/glacier/llms.txt> (every page as
Markdown, one line each); read the page for a topic before you guess an option or a file layout.
Every folder here has a `README.md`, and every script prints its options with `--help`.

## 1. Find out which environment this is

The clone runs in one of four environments, all with the analysis packages and the readers.
Ask the user if it is not clear; the commands differ.

| environment | how to recognise it | how a script runs |
|---|---|---|
| **analysis venv** | `~/.venvs/glacier_analysis` (made by `env/setup_analysis_env.sh` of this clone) | `source ~/.venvs/glacier_analysis/bin/activate`, then `python analysis/...` |
| **Mac wheel** (glacier-macos) | `~/.venvs/glacier-VER`; this clone usually at `~/glacier-work/glacier-analysis` | `source ~/.venvs/glacier-VER/bin/activate`, then `python analysis/...` |
| **production container** | `docker` or `apptainer` on the host; this clone inside the folder mounted at `/work` (`$WORK/glacier-analysis`, `/work/glacier-analysis` inside) | wrapped: `docker run --rm --user "$(id -u):$(id -g)" -v "$WORK:/work" -w /work/glacier-analysis IMAGE python analysis/...` (no `--gpus` for analyses; Apptainer: `apptainer exec --pwd /work/glacier-analysis --bind "$WORK:/work" glacier_prod.sif python ...`) |
| **GLACIER source build** | a conda env (`js_fno`) and a glacier checkout with `external/xscape/build_gpu` | `conda activate js_fno`, then `python analysis/...` (`source env/use_tree.sh <tree>` only for another tree than the env's own) |

On a Mac the user's Terminal runs zsh, which hands a pasted `# comment` on to the command unless
`interactivecomments` is on, and then runs nothing of the pasted block (`zsh: number expected`):
give commands without comments (a `setopt` as the block's first line comes too late), or have
the user add `setopt interactivecomments` to `~/.zshrc` once.

Check it: `python env/check_env.py` (the packages), `python env/check_env.py OUTDIR` (also
opens every file of a production). The analyses need **GLACIER** (`pyglacier`, with the readers'
`read_units`, `pyglacier.kinematics`, `jets`, `stitching`): with an older installation they fail
with `AttributeError: ... parse_decay_to` or a message from `analysis/common`. For js-contrib
v1.9 (the package `jetscape`), use this repository's tag `v1.9`.

## 2. First check: one event

GLACIER's first event (one central Au+Au event at 200 GeV, `prod_jet/run_prod_jet_single.py
--events 1 --seed 1 --user-xml ../config/AuAu_JS_tune_AA22_3d.xml --pthat-min 30 --pthat-max 40
--parton-ymax 1 --outdir OUT_AUAU`, in the user's copy of its examples), analysed from this clone:

```bash
python analysis/tutorials/first_event.py OUT_AUAU   # the event record, dN_ch/deta, <pT>, the jets (holes subtracted)
```

On a production: `python env/check_env.py OUTDIR`, then the analysis of the user's question.

## 3. What is here

| path | what |
|---|---|
| `analysis/tutorials/` | `first_event.py`; the notebooks `hadron_distributions`, `jet_fastjet`, `jet_fastjet_awkward` (set `HADRON_DIR`) |
| `analysis/wake_hadrons.py`, `wake_observables.py` | the jet's wake at hadron and hydro level over a production; their notebooks need `WAKE_HAD`, `WAKE_OBS` |
| `analysis/AuAu-RHIC/` | the one-stage Au+Au R<sub>AA</sub> validation: `run_validation.sh` (makes the samples), `auau_raa.py`, `pp_ref_check.py`, the notebook and the tracked results |
| `analysis/OO-RHIC/` | O+O at RHIC: `oo_bias.py` (makes the samples), `oo_analysis_rhic.py`, `oo_bias_jets.py` |
| `analysis/PbPb-LHC/` | Pb+Pb 5.02 TeV R<sub>AA</sub>: `pbpb_raa.py`, the notebooks |
| `analysis/zjet/`, `analysis/jetcorr/`, `analysis/dijet/` | Z+jet and Z+hadron (`mix.py`, `qa.py`, `wake_iso.py`, ...), the jet maps they share, the dijet Δη analyses |
| `analysis/bulk/` | N<sub>ch</sub>, [p<sub>T</sub>], v<sub>n</sub>{2}: `bulk_obs.py`; `extra_hard_hists.py` (needs `--extra-hard` campaigns) |
| `analysis/liquefier-scan/` | the liquefier scan: `run_scan.sh` (makes the samples), `scan_summary.py`, the notebooks |
| `analysis/common/` | what the analyses share: `decay` (`--decay-to`), `stitch_rule`, `hstat` |
| `analysis_root/` | the C++ reader `HadronFileReader.h` and ROOT macros (needs ROOT next to the environment) |
| `rivet_ana/` | the Rivet analyses on HepMC3 files (a separate `rivet` conda environment) |
| `env/` | the analysis venv: `setup_analysis_env.sh`, `check_env.py`, `use_tree.sh`, `environment.yml` |
| `validation/` | validation studies of the production: `liquefier_frame_test`, `liquefier_in_2d`, `hydro_hist_vs_surface` (their `make_data.sh` / `run_study.sh` run GLACIER's drivers: ask first, section 6) |
| `tests/` | `python -m pytest tests` (with `JS_EXAMPLE` set, section 5) |

## 4. Reading the files

| file (in a production's OUTDIR) | content | reader |
|---|---|---|
| `<stem>.h5` | the hydro pair: `arr` (jet leg), `arr_bg` (background) | `h5py` (after `import hdf5plugin`) |
| `<stem>_particlize.h5` | freeze-out surfaces, final partons, event table | `pyglacier.particlize_h5.ParticlizeFile` |
| `<stem>_hadrons_{bulk_jet,bulk_bg,jet_frag,extra_frag}.h5` | hadrons: medium + wake, medium alone, jet fragments, extra hard scatterings | `pyglacier.hadrons_h5.HadronFileReader` |
| `<stem>_hadrons.root` | the hadrons as ROOT files (GLACIER's `glacier-to-root`) | uproot, `analysis_root/HadronFileReader.h` |

```python
import numpy as np
from pyglacier.hadrons_h5 import HadronFileReader
with HadronFileReader("/path/to/campaign") as r:            # a directory, a file or a glob
    print(r.n_files, r.n_events, r.tags())
    dn, err = r.hist("bulk_bg", "pt", np.linspace(0, 4, 41), mask="charged")   # per event
    wake, werr = r.jet_minus_background("phi", np.linspace(-np.pi, np.pi, 33), mask="charged")
```

- **A script of your own** builds on the readers' blocks: `pyglacier.hadrons_h5.read_units`
  (the hadrons of a file's events at a decay level), `pyglacier.kinematics`, `pyglacier.stitching`,
  and for jets `analysis/common/jets.py` (anti-k<sub>T</sub> from the package, the hole subtraction,
  the leading track, quark/gluon) (p&#770;<sub>T</sub> windows and
  errors). Page: <https://glacier-hic.github.io/glacier/analysis/writing/>. Start from
  `analysis/tutorials/first_event.py` or the R<sub>AA</sub> example on that page.
- **Decay levels.** Productions store the hadrons at the base level (π⁰, η, Σ⁰, K⁰ undecayed).
  Every reader takes `decay_to`, default `"auto"` (base-level files decayed to `"standard"` with
  mother links); scripts take `--decay-to`, notebooks `DECAY_TO`. Plain `h5py` gives the stored,
  undecayed hadrons: use a reader.
- **Always `import hdf5plugin`** before plain `h5py`: the files are Blosc-compressed.
- **Notebooks** read their inputs from environment variables named in their first code cell
  (`HADRON_DIR`, `WAKE_HAD`, `WAKE_OBS`, ...); most stop with the variable's name when it is unset.
- **ROOT files:** GLACIER's `glacier-to-root` (section 5 for where it is); O+O campaigns with
  `--tags bulk_bg,jet_frag`.
- **Rivet:** HepMC3 files from GLACIER's `glacier-to-hepmc3`, always
  with the campaign's collision, `--beams Au,Au,200` (best practice; without beams Rivet stops
  with `Could not identify beam particles`). Without `--beams` the converter takes the collision
  from the files and warns when it finds none.
  Then, in the `rivet` environment, `rivet_ana/README.md`.

## 5. Making input files: GLACIER's productions

The productions are GLACIER's, not this repository's. Its drivers and tools are found from any
environment:

```bash
EX=$(python -c 'from pyglacier import paths; print(paths.production_dir())')   # GLACIER's production drivers
export JS_EXAMPLE=$EX                       # what the scripts here use (use_tree.sh sets it for another tree)
```

- The scripts here that **make their own input files** run those drivers:
  `AuAu-RHIC/run_validation.sh` (its `quick` part is a test of a few minutes), `AuAu-RHIC/run_bulk.sh`,
  `liquefier-scan/run_scan.sh`, `OO-RHIC/oo_bias.py`, the `make_data.sh` scripts of `zjet/`.
  They need X-SCAPE with a GPU: the container (with `--gpus all`), the Mac wheel or a source
  build, not the analysis venv. `run_validation.sh` and `run_bulk.sh` take `--dry-run`: show its
  output to the user first. The others start jobs at once: read their README and header, and
  ask before running them.
- **For anything about running a production** (the drivers, campaigns, stage 2, clusters), read
  GLACIER's instructions for assistants: `AGENTS.md` in its examples
  (`python -c 'from pyglacier import paths; print(paths.examples_dir())'`), or in the user's copy
  of them (`~/glacier-work/examples`, `$WORK/examples`).
- The installed examples (`$EX` in the container and the wheel) are read-only: productions write
  to an output directory of the user's (`--outdir`, `run_jobs.sh`'s OUTDIR).

## 6. Rules

1. **Test small first.** One file or a few events (`--max-events`, `MAX_EVENTS`) before a whole
   campaign. Do not start a production, a long job or a large download (the OSDF data sets are
   GBs) without the user's explicit go.
2. **Never write into the installation**: not into `/opt/X-SCAPE`, the wheel's
   `site-packages`, GLACIER's production drivers and examples (`$EX`) or a source tree the user does not develop.
   Write results into this clone or the user's directories.
3. **Do not overwrite the tracked results** (`analysis/*/results/`, `rivet_ana/results/`): they
   are the published figures' inputs. Give the scripts `--tag`, `-o` or `--out`.
4. **Do not delete or overwrite production output.**
5. **Oversamples are not events.** The N oversamples of one hadron file unit are N samplings of
   the same hydro event. Average them per event, then average over events; the readers' `hist`,
   `total` and `jet_minus_background` do this. Statistical errors come from the number of events.
6. **Know which error you report.** The reader's default error treats every hadron as
   independent (compound Poisson); resonance decays make it about 20 % too small for soft
   multiplicities. Files hadronized with `--correlated` need the paired error, which
   `jet_minus_background` selects by itself.
7. **The analyses are examples, not vetted results.** Say so when you show a physics number,
   and state the cuts, the number of events and the campaign it came from.
8. **Do not invent options, file names or dataset names.** Check `--help`, the folder's
   `README.md`, GLACIER's `h5_inspect.py FILE`, or the website.
9. **Report what ran.** Quote the command, where the output is, and the lines that show
   success or failure.

## 7. Where to look things up

| topic | page |
|---|---|
| the setups and where this clone goes | <https://glacier-hic.github.io/glacier/install/> |
| what a production writes; hadrons, jets, the wake, O+O, R<sub>AA</sub>, ROOT | <https://glacier-hic.github.io/glacier/analysis/> |
| an analysis of your own | <https://glacier-hic.github.io/glacier/analysis/writing/> |
| HepMC3 and Rivet | <https://glacier-hic.github.io/glacier/rivet/> |
| the productions (making input files) | <https://glacier-hic.github.io/glacier/run/> |
| the whole site in one file | <https://glacier-hic.github.io/glacier/llms-full.txt> |
