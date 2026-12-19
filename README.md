# glacier-analysis

> **Documentation: <https://glacier-hic.github.io/glacier/>**: the setups, running the productions, and the analyses:
> [Analyse](https://glacier-hic.github.io/glacier/analysis/) (what a production writes, hadrons, jets with FastJet, the wake,
> O+O, the Au+Au R<sub>AA</sub>, ROOT), [Writing an analysis](https://glacier-hic.github.io/glacier/analysis/writing/) (the
> building blocks in the `pyglacier` package), [Rivet / HepMC](https://glacier-hic.github.io/glacier/rivet/), and where this
> repository goes in each setup ([Choose your setup](https://glacier-hic.github.io/glacier/install/#two-folders-of-yours-the-examples-and-the-analyses)).

The physics analyses of the [GLACIER](https://github.com/glacier-hic/glacier) productions:
R_AA, the jet wake, Z+jet, bulk and flow, O+O and Pb+Pb, with their notebooks, the C++ ROOT
readers and the Rivet analyses, as worked examples of how to use the output. Split from
js-contrib with its history (2026-12) as glacier-analysis, and renamed glacier-analysis when the
project moved to the glacier-hic organization.

**This repository analyses the files; [GLACIER](https://github.com/glacier-hic/glacier)
produces them.** To run the simulations and the productions that write the files (the drivers,
campaigns, the second stage, clusters), use GLACIER: its production drivers and examples
(`glacier-examples` in the container and the Mac wheel) and the website's
[Run](https://glacier-hic.github.io/glacier/run/) section, starting with
[Your first event](https://glacier-hic.github.io/glacier/run/first-event/).
Published productions to analyse without running one are on the
[OSDF](https://glacier-hic.github.io/glacier/run/osdf/).

The analyses only read production files, through GLACIER's readers (the `pyglacier`
package), so they need neither X-SCAPE nor a GPU, and they change at their own pace.

**All you need is this repository**, cloned, and an environment with the readers (GLACIER;
for js-contrib v1.9, this repository's tag `v1.9`). That can be the analysis venv this repository makes, on any computer, or the
production container or the Mac wheel, which carry the same analysis packages; in each you run
the analyses from your clone:

| setup | where the clone goes | the environment |
|---|---|---|
| any computer | anywhere, e.g. `~/glacier-analysis` | `env/setup_analysis_env.sh` ([below](#environment)) |
| Mac wheel (glacier-macos) | next to the examples, `~/glacier-work/glacier-analysis` | the wheel's: `source ~/.venvs/glacier-1.0.0/bin/activate`, nothing more |
| production container | into the folder you mount at `/work`: `work/glacier-analysis`, `/work/glacier-analysis` inside | the image's (not the `-slim` tags) |
| GLACIER source build | anywhere | its conda env: `conda activate js_fno`, nothing more |

```bash
git clone https://github.com/glacier-hic/glacier-analysis.git ~/glacier-work/glacier-analysis   # e.g. next to the Mac wheel's examples
cd ~/glacier-work/glacier-analysis && python analysis/tutorials/first_event.py ~/glacier-work/out_auau   # GLACIER's first event, analysed

git clone https://github.com/glacier-hic/glacier-analysis.git work/glacier-analysis       # the container: in the mounted folder
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/work:/work" -w /work/glacier-analysis \
  ghcr.io/glacier-hic/glacier-prod:cu126-v1.0.0 python analysis/tutorials/first_event.py /work/out_auau
```

Only the scripts that make their own input files (below) run X-SCAPE, and so need the container,
the wheel or a source build, with a GPU. Step by step, per setup:
[From zero to an analysed event](https://glacier-hic.github.io/glacier/#from-zero-to-an-analysed-event).

| Folder | What |
|---|---|
| `analysis/` | the analyses by system and observable: `AuAu-RHIC`, `OO-RHIC`, `PbPb-LHC`, `zjet`, `jetcorr`, `bulk`, `dijet`, `liquefier-scan`, the wake scripts and notebooks |
| `analysis/common/` | what analyses of several folders share: the decay level and its passing to worker processes, the R_AA inputs and stitching rule, the weighted statistics (`hstat`), the jet prescriptions (`jets`); the generic parts are GLACIER's `pyglacier` package (`hadrons_h5.read_units`, `kinematics`, `jets.antikt`, `stitching`) |
| `analysis_root/` | the C++ reader `HadronFileReader.h` and ROOT macros |
| `rivet_ana/` | the Rivet analyses, on HepMC3 files from GLACIER's converter |
| `env/` | the analysis environment: `setup_analysis_env.sh`, the requirement lists, `check_env.py` |
| `validation/` | validation studies of the production: the liquefier's frame (`liquefier_frame_test`), the 2+1D wake against 3D (`liquefier_in_2d`), hadrons from the saved hydro history (`hydro_hist_vs_surface`) |
| `tests/` | the analyses' tests |

## Environment

```bash
env/setup_analysis_env.sh ~/.venvs/glacier_analysis                     # GLACIER cloned into the venv
env/setup_analysis_env.sh ~/.venvs/glacier_analysis --glacier ~/glacier  # or a checkout of yours
```

The readers come from GLACIER's pyglacier (without its compiled core; `import jetscape` is the
same package) and the packages from its extras (`pyglacier[analysis]`, the same list as the
production image and the Mac wheel); `--help` lists the options (visualization, Pythia, FastHydro, OSDF/GCS access, a
Jupyter kernel).

The analyses run in the same three environments as before: this **analysis venv**, the
**Mac wheel**'s venv and the **production container**. All three have the analysis packages;
in each you work from a clone of glacier-analysis ([`env/README.md`](env/README.md)):

```bash
source ~/.venvs/glacier-<version>/bin/activate                       # the Mac wheel: nothing more
docker run --user "$(id -u):$(id -g)" -v "$PWD/work:/work" -w /work/glacier-analysis ...   # the container: the clone in work/
```

A GLACIER source build (for developers) works from its conda environment, `js_fno`: the
install script installs the checkout's pyglacier and glacier-contrib, and pyglacier finds the
checkout's `production/` and build. `source env/use_tree.sh <tree>` is only for pointing a shell
at another tree (a second checkout, another build directory, a js-contrib v1.9 tree).

## Where the production drivers are

Most analyses only need the readers (`pyglacier`, or `jetscape`, the same package). The scripts
that also make their input files (`AuAu-RHIC/run_validation.sh`, the `make_data.sh` scripts,
`liquefier-scan/run_scan.sh`, `OO-RHIC/oo_bias.py`, ...) run GLACIER's drivers, found in its
`production/` folder (js-contrib's `contribs/PyJetscape/example` up to v1.9): `$JS_EXAMPLE`,
else the installed package's (`analysis/js_contrib_paths.py`, `analysis/js_example.sh`).

The READMEs write that folder as `$JS_EXAMPLE` (e.g. `cd $JS_EXAMPLE/prod_jet`). Set it
once per shell:

```bash
export JS_EXAMPLE=$(python -c 'from pyglacier import paths; print(paths.production_dir())')   # any GLACIER setup
export JS_EXAMPLE=~/glacier-work/production        # or your glacier-examples copy (Mac wheel; container: /work/production)
source env/use_tree.sh ~/other-glacier       # another tree than js_fno's own: sets it to that one's
```

The installed folder of the container and the wheel is read-only: give the productions an output
directory of yours (`--outdir`, run_jobs.sh's OUTDIR), or work in your `glacier-examples` copy.

## Versions

glacier-analysis has its own versions, not GLACIER's: the analyses change at their own pace.

- **`main`** is the living version: clone it and `git pull`. It works with GLACIER
  **1.1.0 or newer**; `python env/check_env.py` says so, and fails with an older GLACIER. The
  minimum (`MIN_GLACIER` in `env/check_env.py`) is raised in the commit that makes an analysis
  need newer readers.
- **Publication tags**, `paper-<name>`: the analyses as a result used them. Each tag's
  message records the GLACIER version (and image), the productions and the cuts; a tag can get
  its own Zenodo DOI. Check one out to reproduce that result.
- **`v1.9`**: the analyses for js-contrib v1.9 (below). The tags `glacier-v1.0.0` and
  `glacier-v1.1.0` mark the commits GLACIER 1.0.0 and 1.1.0 were tested with; later GLACIER
  releases get no such tag.

GLACIER's manifest (`glacier.lock.toml`) pins a glacier-analysis commit only as "tested with":
GLACIER's gate runs these tests and analyses against each GLACIER release. It is not a release
of the analyses.

## Tests

```bash
JS_EXAMPLE=<glacier>/production python -m pytest tests
```

They also use the package's test helpers (small synthetic production files), from the same
glacier checkout. The analyses import `pyglacier`: `analysis/common` stops with a message when
it is missing or lacks `read_units` and the `kinematics`, `jets` and `stitching` modules.

**js-contrib v1.9** (the package `jetscape`, the image `xscape-prod:*-v1.9`, the 1.9 Mac wheel):
use glacier-analysis's tag `v1.9` (`git checkout v1.9`), the analyses as they were then; its
`setup_analysis_env.sh` takes `--js-contrib DIR`.
