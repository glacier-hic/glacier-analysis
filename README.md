# js-analysis

> **Documentation: <https://jhputschke.github.io/js-contrib/>**: the setups, running the productions, and the analyses:
> [Analyse](https://jhputschke.github.io/js-contrib/analysis/) (what a production writes, hadrons, jets with FastJet, the wake,
> O+O, the Au+Au R<sub>AA</sub>, ROOT), [Writing an analysis](https://jhputschke.github.io/js-contrib/analysis/writing/) (the
> building blocks in the `jetscape` package), [Rivet / HepMC](https://jhputschke.github.io/js-contrib/rivet/), and where this
> repository goes in each setup ([Choose your setup](https://jhputschke.github.io/js-contrib/install/#two-folders-of-yours-the-examples-and-the-analyses)).

The physics analyses of the [js-contrib](https://github.com/jhputschke/js-contrib) productions:
R_AA, the jet wake, Z+jet, bulk and flow, O+O and Pb+Pb, with their notebooks, the C++ ROOT
readers and the Rivet analyses. Split from js-contrib with its history (2026-12); it will
become `glacier-analysis` when the project moves to the glacier-hic organization.

**This repository analyses the files; [js-contrib](https://github.com/jhputschke/js-contrib)
produces them.** To run the simulations and the productions that write the files (the drivers,
campaigns, the second stage, clusters), use js-contrib: its examples (`xscape-examples` in the
container and the Mac wheel) and the website's [Run](https://jhputschke.github.io/js-contrib/run/)
section, starting with [Your first event](https://jhputschke.github.io/js-contrib/run/first-event/).
Published productions to analyse without running one are on the
[OSDF](https://jhputschke.github.io/js-contrib/run/osdf/).

The analyses only read production files, through js-contrib's readers (the `jetscape`
package), so they need neither X-SCAPE nor a GPU, and they change at their own pace while
js-contrib takes bug fixes only.

**All you need is this repository**, cloned, and an environment with the readers (js-contrib
v1.9 or later). That can be the analysis venv this repository makes, on any computer, or the
production container or the Mac wheel, which carry the same analysis packages; in each you run
the analyses from your clone:

| setup | where the clone goes | the environment |
|---|---|---|
| any computer | anywhere, e.g. `~/js-analysis` | `env/setup_analysis_env.sh` ([below](#environment)) |
| Mac wheel (xscape) | next to the examples, `~/xscape/js-analysis` | the wheel's: `source ~/.venvs/xscape-1.9/bin/activate`, nothing more |
| production container | into the folder you mount at `/work`: `work/js-analysis`, `/work/js-analysis` inside | the image's (not the `-slim` tags) |
| X-SCAPE source build | anywhere | its conda env, with `source env/use_tree.sh <X-SCAPE tree>` |

```bash
git clone https://github.com/jhputschke/js-analysis.git ~/xscape/js-analysis   # e.g. next to the Mac wheel's examples
cd ~/xscape/js-analysis && python analysis/tutorials/first_event.py ~/xscape/out_auau   # js-contrib's first event, analysed

git clone https://github.com/jhputschke/js-analysis.git work/js-analysis       # the container: in the mounted folder
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/work:/work" -w /work/js-analysis \
  jhputschke/xscape-prod:cu126-v1.9 python analysis/tutorials/first_event.py /work/out_auau
```

Only the scripts that make their own input files (below) run X-SCAPE, and so need the container,
the wheel or a source build, with a GPU. Step by step, per setup:
[From zero to an analysed event](https://jhputschke.github.io/js-contrib/#from-zero-to-an-analysed-event).

| Folder | What |
|---|---|
| `analysis/` | the analyses by system and observable: `AuAu-RHIC`, `OO-RHIC`, `PbPb-LHC`, `zjet`, `jetcorr`, `bulk`, `dijet`, `liquefier-scan`, the wake scripts and notebooks |
| `analysis/common/` | what analyses of several folders share: the decay level and its passing to worker processes, the R_AA inputs and stitching rule, the weighted statistics (`hstat`); the generic parts are js-contrib's `jetscape` package (`hadrons_h5.read_units`, `kinematics`, `jets`, `stitching`) |
| `analysis_root/` | the C++ reader `HadronFileReader.h` and ROOT macros |
| `rivet_ana/` | the Rivet analyses, on HepMC3 files from js-contrib's converter |
| `env/` | the analysis environment: `setup_analysis_env.sh`, the requirement lists, `check_env.py` |
| `validation/` | validation studies of the production: the liquefier's frame (`liquefier_frame_test`), the 2+1D wake against 3D (`liquefier_in_2d`), hadrons from the saved hydro history (`hydro_hist_vs_surface`) |
| `tests/` | the analyses' tests |

## Environment

```bash
env/setup_analysis_env.sh ~/.venvs/js_analysis                     # GLACIER cloned into the venv
env/setup_analysis_env.sh ~/.venvs/js_analysis --glacier ~/glacier  # or a checkout of yours
env/setup_analysis_env.sh ~/.venvs/js_analysis --js-contrib ~/js-contrib   # js-contrib up to v1.9
```

The readers come from GLACIER's pyglacier (without its compiled core; `import jetscape` is the
same package) and the packages from its extras (`pyglacier[analysis]`, the same list as the
production image and the Mac wheel); up to v1.9 they came from js-contrib's PyJetscape; `--help` lists the options (visualization, Pythia, FastHydro, OSDF/GCS access, a
Jupyter kernel).

The analyses run in the same three environments as before: this **analysis venv**, the
**Mac wheel**'s venv and the **production container**. All three have the analysis packages;
in each you work from a clone of js-analysis ([`env/README.md`](env/README.md)):

```bash
source ~/.venvs/xscape-<version>/bin/activate                       # the Mac wheel: nothing more
docker run --user "$(id -u):$(id -g)" -v "$PWD/work:/work" -w /work/js-analysis ...   # the container: the clone in work/
```

An X-SCAPE source build (for developers) works from its conda environment with
`source env/use_tree.sh <X-SCAPE tree>`.

## Where the production drivers are

Most analyses only need the readers (`pyglacier`, or `jetscape`, the same package). The scripts
that also make their input files (`AuAu-RHIC/run_validation.sh`, the `make_data.sh` scripts,
`liquefier-scan/run_scan.sh`, `OO-RHIC/oo_bias.py`, ...) run GLACIER's drivers, found in its
`production/` folder (js-contrib's `contribs/PyJetscape/example` up to v1.9): `$JS_EXAMPLE`,
else the installed package's (`analysis/js_contrib_paths.py`, `analysis/js_example.sh`).

The READMEs write that folder as `$JS_EXAMPLE` (e.g. `cd $JS_EXAMPLE/prod_AuAu_0_10_jet`). Set it
once per shell:

```bash
export JS_EXAMPLE=$(python -c 'from pyglacier import paths; print(paths.production_dir())')   # any GLACIER setup
export JS_EXAMPLE=~/xscape/production        # or your xscape-examples copy (Mac wheel; container: /work/production)
source env/use_tree.sh ~/glacier             # a source build: sets it to the checkout's
```

The installed folder of the container and the wheel is read-only: give the productions an output
directory of yours (`--outdir`, run_jobs.sh's OUTDIR), or work in your `xscape-examples` copy.

## Tests

```bash
JS_EXAMPLE=<glacier>/production python -m pytest tests     # js-contrib up to v1.9: <js-contrib>/contribs/PyJetscape/example
```

They also use js-contrib's test helpers (small synthetic production files), from the same
js-contrib. The analyses need js-contrib main from 2026-12-08 (v1.9 on): `analysis/common`
stops with a message when the `jetscape` found lacks `read_units` and the `kinematics`,
`jets` and `stitching` modules.
