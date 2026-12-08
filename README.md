# js-analysis

The physics analyses of the [js-contrib](https://github.com/jhputschke/js-contrib) productions:
R_AA, the jet wake, Z+jet, bulk and flow, O+O and Pb+Pb, with their notebooks, the C++ ROOT
readers and the Rivet analyses. Split from js-contrib with its history (2026-12); it will
become `glacier-analysis` when the project moves to the glacier-hic organization.

The analyses only read production files, through js-contrib's readers (the `jetscape`
package), so they need neither X-SCAPE nor a GPU, and they change at their own pace while
js-contrib takes bug fixes only.

| Folder | What |
|---|---|
| `analysis/` | the analyses by system and observable: `AuAu-RHIC`, `OO-RHIC`, `PbPb-LHC`, `zjet`, `jetcorr`, `bulk`, `dijet`, `liquefier-scan`, the wake scripts and notebooks |
| `analysis/common/` | what analyses of several folders share: the decay level and its passing to worker processes, the R_AA inputs and stitching rule, the weighted statistics (`hstat`); the generic parts are js-contrib's `jetscape` package (`hadrons_h5.read_units`, `kinematics`, `jets`, `stitching`) |
| `analysis_root/` | the C++ reader `HadronFileReader.h` and ROOT macros |
| `rivet_ana/` | the Rivet analyses, on HepMC3 files from js-contrib's converter |
| `env/` | the analysis environment: `setup_analysis_env.sh`, the requirement lists, `check_env.py` |
| `tests/` | the analyses' tests |

## Environment

```bash
env/setup_analysis_env.sh ~/.venvs/js_analysis                     # js-contrib cloned into the venv
env/setup_analysis_env.sh ~/.venvs/js_analysis --js-contrib ~/js-contrib   # or a checkout of yours
```

The readers come from js-contrib's PyJetscape (without its compiled core) and the packages
from its extras (`pyjetscape[analysis]`, the same list as the production image and the Mac
wheel); `--help` lists the options (visualization, Pythia, FastHydro, OSDF/GCS access, a
Jupyter kernel).

The analyses run in the same three environments as before: this **analysis venv**, the
**Mac wheel**'s venv and the **production container**. All three have the analysis packages;
in each you work from a clone of js-analysis ([`env/README.md`](env/README.md)):

```bash
source ~/.venvs/xscape-<version>/bin/activate                       # the Mac wheel: nothing more
docker run -v ~/js-analysis:/work/js-analysis ...                   # the container: mount the clone
```

An X-SCAPE source build (for developers) works from its conda environment with
`source env/use_tree.sh <X-SCAPE tree>`.

## Where js-contrib is

Most analyses only need the `jetscape` readers. The scripts that also make their input files
(`AuAu-RHIC/run_validation.sh`, the `make_data.sh` scripts, `liquefier-scan/run_scan.sh`,
`OO-RHIC/oo_bias.py`, ...) run js-contrib's drivers, found in its
`contribs/PyJetscape/example` folder: `$JS_EXAMPLE`, else the installed `jetscape` package's
(`analysis/js_contrib_paths.py`, `analysis/js_example.sh`).

The READMEs write that folder as `$JS_EXAMPLE` (e.g. `cd $JS_EXAMPLE/prod_AuAu_0_10_jet`). Set it
once per shell:

```bash
export JS_EXAMPLE=$(python -c 'from jetscape import paths; print(paths.examples_dir())')   # any setup
export JS_EXAMPLE=~/xscape/examples          # or your xscape-examples copy (Mac wheel, container: /work/examples)
source env/use_tree.sh ~/JetScape/X-SCAPE    # a source build: sets it to the tree's
```

The installed folder of the container and the wheel is read-only: give the productions an output
directory of yours (`--outdir`, run_jobs.sh's OUTDIR), or work in your `xscape-examples` copy.

## Tests

```bash
JS_EXAMPLE=<js-contrib>/contribs/PyJetscape/example python -m pytest tests
```

They also use js-contrib's test helpers (small synthetic production files), from the same
js-contrib. The analyses need js-contrib main from 2026-12-08 (v1.9 on): `analysis/common`
stops with a message when the `jetscape` found lacks `read_units` and the `kinematics`,
`jets` and `stitching` modules.
