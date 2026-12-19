# env — the environment of glacier-analysis

A Python venv for people who get the files of a production and want to analyse or look at
them, but don't run X-SCAPE. How to read the files in it, FastJet, ROOT and the notebooks:
[`docs/README_analysis.md`](https://github.com/glacier-hic/glacier/blob/main/docs/notes/README_analysis.md). It needs a Python ≥ 3.10 and GLACIER's readers, the
package `pyglacier` (`setup_analysis_env.sh` clones the glacier repository into the venv, or
takes yours with `--glacier DIR`; for js-contrib v1.9 use glacier-analysis's tag `v1.9`); it doesn't
need X-SCAPE, MUSIC, ROOT, conda or the compiled `pyjetscape_core`. The analyses run in three environments, the same three as before the
analyses had their own repository; each has the analysis packages (PyJetscape's `analysis`
extra), and in each you work from a clone of glacier-analysis:

| environment | how |
|---|---|
| **the analysis venv** | `env/setup_analysis_env.sh`, below |
| **the Mac wheel** (glacier-macos) | its venv already has the packages: clone glacier-analysis and run from there, [below](#with-the-mac-wheel) |
| **the production container** | the image has the packages (not the `-slim` tags): mount your clone, [below](#in-the-production-container) |

A source build of X-SCAPE (the fourth setup, for developers) works too, from its conda
environment: [below](#with-an-x-scape-source-build-conda).

```bash
git clone https://github.com/glacier-hic/glacier-analysis.git
cd glacier-analysis
env/setup_analysis_env.sh           # venv in ~/.venvs/glacier_analysis (glacier cloned into it)
source ~/.venvs/glacier_analysis/bin/activate
python env/check_env.py /path/to/out  # opens every file in a production directory
```

**On a Mac** `python3` is often Apple's 3.9: pass a newer one,
`env/setup_analysis_env.sh --python /opt/homebrew/bin/python3`. This venv is
also the way to the **3D visualization** on a Mac: the Mac wheel has no PyVista, while this
venv installs it by default ([`contribs/Visualization`](https://github.com/glacier-hic/glacier-contrib/blob/main/contribs/Visualization/README.md#environment);
tested on an M3 Max, 2026-10-29).

| file | purpose |
|---|---|
| `setup_analysis_env.sh` | makes or updates the venv, gets MUSIC's EoS tables (EOS 9 and 91), runs `check_env.py` |
| pyglacier's extras (glacier's `python/pyproject.toml`) | the package lists, one place for the venv, the production image and the Mac wheel: `analysis` (HDF5 readers, uproot, the analysis notebooks with fastjet, vector, particle, hist and mplhep, Jupyter, pelicanfs for the OSDF), `viz` (pyvista with vtk, imageio, imageio-ffmpeg for `contribs/Visualization`; installed by default, `--no-viz` skips it), `gcs` and `pythia` (below) |
| `requirements_extra.txt` | glacier-analysis's own additions, what an analysis needs beyond those lists |
| the `pythia` extra | Pythia 8 as the PyPI wheel `pythia8mc` (8.312, the image's version), for quick Pythia studies, the Pythia 8 references of `analysis/AuAu-RHIC` (`refs/pythia_ref.py`) and the string diagnostics of `analysis/OO-RHIC` on branch `oo_rhic_run`; installed by default as a separate, wheels-only step that never stops the setup: skipped with a note where there is no wheel (wheels: Linux x86_64 Python 3.9–3.13, Apple-silicon macOS ≥ 13 Python 3.9–3.12) and where a `pythia8` Python module already exists (a JETSCAPE or X-SCAPE build with Pythia's Python interface); `--no-pythia` skips it. Not for the production image, whose own Pythia shares the prefix. The Mac wheel (xscape-macos) bundles the C++ Pythia only (8.310 in version 1.5, with its own xmldoc inside the `xscape` package) and has no Python module: the wheel installs beside it, but `import jetscape` sets `PYTHIA8DATA` to the bundled xmldoc, so a `pythia8mc` Pythia in the same process needs its own xmldoc path |
| the `gcs` extra | optional: Google Cloud Storage (gcsfs, google-cloud-storage), see [Remote files](#remote-files-google-cloud-storage-and-pelicanosdf) |
| `check_env.py` | checks the packages, the Blosc filter, PyROOT, the EoS tables and off-screen rendering; with a directory, opens its pair, hadron and ROOT files |
| `environment.yml` | the same as one conda env, ROOT included (see [With ROOT](#with-root)) |

## With the Mac wheel

The Mac wheel's venv has the analysis packages (`glacier-macos` requires `pyglacier[analysis]`)
and its own production drivers and configs (in the wheel): clone glacier-analysis
and run from the clone in that venv.

```bash
source ~/.venvs/glacier-<version>/bin/activate
git clone https://github.com/glacier-hic/glacier-analysis.git ~/glacier-analysis
cd ~/glacier-analysis && python analysis/wake_hadrons.py ...
```

The installed `jetscape` points the analyses at the wheel's drivers (`pyglacier.paths`), so no
`JS_EXAMPLE` is needed; the scripts that make data run them with the wheel's X-SCAPE on the
Mac's GPU. The wheel has no PyVista: for the 3D visualization, the analysis venv above.

## In the production container

The image has the analysis packages (PyJetscape's `analysis` extra; not the `-slim` tags)
and its own production drivers, but not the analyses: clone glacier-analysis on the host and mount it,
so the results land in your clone.

```bash
git clone https://github.com/glacier-hic/glacier-analysis.git ~/glacier-analysis
docker run --rm -it -v ~/glacier-analysis:/work/glacier-analysis -v /data:/data <image> bash
cd /work/glacier-analysis && python analysis/wake_hadrons.py ...
```

Inside the container the installed `jetscape` points the analyses at the image's js-contrib,
so no `JS_EXAMPLE` is needed; the scripts that make data run the image's drivers and write
into `--out` / `$OUT` (your clone's `runs/`, or a mounted folder). With Apptainer, `--bind`
instead of `-v`. More: [`README_Container_Usage.md`](https://github.com/glacier-hic/glacier/blob/main/packaging/container/README_Container_Usage.md).

## With an X-SCAPE source build (conda)

**GLACIER 1.3 and later, `js_fno` from its install script:** nothing to do. The script installs
the checkout's pyglacier and glacier-contrib (editable), and `pyglacier.paths` finds the
checkout's `production/` and `external/xscape/build_gpu`:

```bash
conda activate js_fno
python analysis/wake_hadrons.py ...                                  # from your glacier-analysis clone
```

**Another tree than the environment's own** (a second checkout or worktree, another build
directory, a js-contrib v1.9 tree, or an environment of your own such as `fno_env_mlx` on the
M3 without the packages installed): `use_tree.sh` points the current shell at it; nothing is
installed:

```bash
conda activate js_fno
source ~/glacier-analysis/env/use_tree.sh ~/other-glacier             # [BUILD_DIR], default external/xscape/build_gpu
python analysis/wake_hadrons.py ...
```

It sets `PYTHONPATH` (a glacier checkout's `python/` and glacier-contrib's FastHydro, from
`external/glacier-contrib` from GLACIER 1.3 on, X-SCAPE's `external_packages/js-contrib` before; an X-SCAPE
tree of js-contrib v1.9: its PyJetscape and FastHydro `python/`), `JS_EXAMPLE` (the drivers and
configs that the data-making scripts run: the checkout's `production/`, js-contrib's
`contribs/PyJetscape/example`) and `JETSCAPE_BUILD`. Source it again with another checkout to
switch (production, a worktree, a v1.9 tree); it works in bash and zsh. The analysis packages come from that environment: add
missing ones with conda, not pip, which may replace the numpy the tree's `pyjetscape_core`
is built against.

**Or once, by installing:** with one tree you always use, PyJetscape can be installed into the
conda env instead, as an editable package (only its Python files; the compiled core stays in
the tree):

```bash
conda activate js_fno
pip install --no-deps -e ~/JetScape/X-SCAPE/external_packages/js-contrib/contribs/PyJetscape
```

Then `import jetscape` works in every shell of that env, and `pyglacier.paths` gives the
analyses that tree's drivers and build, with no `JS_EXAMPLE`. Two cautions:

- `--no-deps`: without it pip installs PyJetscape's dependencies and may replace the numpy
  (and h5py) the tree's `pyjetscape_core` is built against.
- It ties the env to that one tree: a second tree (glacier, a worktree) would still import
  the installed one's readers. `use_tree.sh` (or `PYTHONPATH`) comes first and overrides it
  for a shell; `pip uninstall pyjetscape` takes it out again.

## What works in it

| | files it reads |
|---|---|
| `pyglacier.hadrons_h5` (`HadronFileReader`, `HadronFile`), `pyglacier.particlize_h5`, `pyglacier.showers` | `<stem>_particlize.h5`, `<stem>_hadrons_*.h5`, `<stem>.h5` |
| [`glacier-to-root`](https://github.com/glacier-hic/glacier/blob/main/python/pyglacier/h5_to_root.py): hadron files → RNTuple or TTree, written with uproot, or with ROOT if PyROOT imports ([With ROOT](#with-root)) | the hadron files |
| the ROOT files, read with uproot (`uproot.open(...)["bulk_jet"].arrays()`) | `*_hadrons.root`, `campaign_*.root` |
| [`jet_wake.ipynb`](https://github.com/glacier-hic/glacier/blob/main/examples/analysis/jet_wake.ipynb) | a pair file and its hadron files |
| [`PyJetscape/example/analysis`](../analysis/README.md): `jet_edep_balance_check.py`, `wake_observables.py`, `wake_hadrons.py`, their notebooks, `tutorials/hadron_distributions.ipynb`, `tutorials/jet_fastjet*.ipynb` | a production directory |
| [`Visualization`](https://github.com/glacier-hic/glacier-contrib/blob/main/contribs/Visualization/README.md): `hydro_jet_particles_pyvista.py`, `wake_pyvista.py` (`--movie`, `--vtk-dir`) | a pair file (+ its hadron files) |

**What doesn't work in it:** anything that runs X-SCAPE, i.e. `run_prod_jet.py`,
`run_jobs.sh`, `hadronize.py`/`run_hadronize.py` (iSS and the Pythia fragmentation are in
`pyjetscape_core`), and `hydro_pyvista.py`/`hydro_jet_pyvista.py` without `--file`, which
evolve a live event. The ROOT macros and the C++ reader in
[`analysis_root`](../analysis_root/README.md) need ROOT itself
([With ROOT](#with-root)); the distributions of `hadron_distributions.C` are also in
`analysis/tutorials/hadron_distributions.ipynb`.

## Decays with history and HepMC3 files

`pyglacier.decays` decays stored hadrons to a chosen level (`"base"`, `"standard"`: stable at
c&tau; > 10 mm, ...) and records the mother of every product; the h5 &rarr; HepMC3 converter
(decay-history work, after v1.7) writes HepMC3 files for Rivet. `setup_analysis_env.sh` installs
`pyhepmc` with the analysis list (the `pyjetscape[analysis]` extra); the
decays need Pythia's Python module where there is no compiled core:

| environment | decays (`pyglacier.decays`) | HepMC3 (`pyhepmc`) |
|---|---|---|
| this venv | Pythia's Python module, installed by the setup's default Pythia step: `pythia8mc` 8.312.1 on Linux x86_64 (the image's Pythia, Python up to 3.13), 8.318.3 on Apple-silicon macOS 15 or later (Python 3.9&ndash;3.14). Linux aarch64 has no wheel: use the production container there (building Pythia from source, about 12 min on a GB10, also works) | installed (`pyhepmc` 2.16: wheels for Linux x86_64 and aarch64, Apple-silicon macOS, Windows; Python 3.10&ndash;3.14) |
| the Mac wheel (glacier-macos) | nothing: `pyjetscape_core` carries the C++ decayer (`HadronDecayer`) from the js-contrib release that includes it on; its Pythia is the bundled 8.310, so decays differ from Linux's 8.312 (recorded as `decay_pythia_version`) | `pip install pyhepmc` until a wheel release includes it |
| the production image | both backends (C++ decayer, conda-forge's `pythia8` module) | `pyhepmc` 2.16.1, in every tag |

`Decayer(backend="auto")` takes the C++ decayer when `pyjetscape_core` has it, else
Pythia's Python module (`pythia8` or `pythia8mc`); with the same Pythia version, seed and
input order both give identical output. The Python backend uses its own Pythia's xmldoc, so
the wheel's `PYTHIA8DATA` does not interfere. Rivet itself is not on PyPI: conda-forge's
`rivet` or the Rivet container.

**Fallback and override: the container.** Where a by-hand install is not possible or not
wanted, run the analysis in the production image
([analysis only](https://github.com/glacier-hic/glacier/blob/main/packaging/container/README_Container_Usage.md#3-analysis-only)); an image older than these
packages gets `pyhepmc` from a shared folder, installed once with the image's own Python
([Python packages that are not in the image](https://github.com/glacier-hic/glacier/blob/main/packaging/container/README_Container_Usage.md#23-python-packages-that-are-not-in-the-image)):
`pip install --target /work/pylib pyhepmc`, then `PYTHONPATH=/work/pylib:...`.

Check: `python -c "from pyglacier.decays import Decayer; print(Decayer('standard').info())"`
(prints the backend and Pythia version) and `python -c "import pyhepmc"`.

## Options

```bash
env/setup_analysis_env.sh [VENV_DIR] [options]
```

| option | |
|---|---|
| `VENV_DIR` | where the venv goes (default `~/.venvs/glacier_analysis`). An existing venv is updated. Until GLACIER 1.1.0 the default was `~/.venvs/js_analysis`: without `VENV_DIR`, an existing `~/.venvs/js_analysis` is updated (with a note) as long as there is no `~/.venvs/glacier_analysis`, so no second venv of ~1.6 GB is made. |
| `--python PY` | the interpreter for the venv (default `python3`; ≥ 3.10). In an active conda env `python3` is the env's, and the venv breaks when that env goes: run `conda deactivate` first, or pass `--python /usr/bin/python3` (the script notes it) |
| `--uv` | make the venv and install with [uv](https://docs.astral.sh/uv/), much faster |
| `--system-site-packages` | let the venv see the packages of the Python it is made from, e.g. PyROOT of a conda env with ROOT ([With ROOT](#with-root)). On an existing venv, it switches this on. |
| `--no-viz` | skip the `viz` extra (pyvista/vtk/ffmpeg: ~0.6 GB of the ~1.6 GB) |
| `--no-pythia` | skip the `pythia` extra (Pythia 8, `pythia8mc`) |
| `--with-fasthydro` | also install [FastHydro](https://github.com/glacier-hic/glacier-contrib/blob/main/contribs/FastHydro/README.md) (`jetscape-fasthydro`), for FastHydro's own files and readers (`fast_data`, `fasthydro.browse`). **Not needed for the `prod_jet` files**; the visualization falls back to `pyglacier.showers` without it. The FastHydro solver also needs `pip install torch`. |
| `--with-gcs` | also install the Google Cloud Storage interfaces, the `gcs` extra: gcsfs (`gs://` URLs for fsspec, h5py and uproot) and Google's `google-cloud-storage` client |
| `--no-pelican` | ignored: pelicanfs (`osdf://` and `pelican://` URLs for fsspec, h5py and uproot) is in the analysis list since 2026-11 |
| `--eos-table PATH` | copy MUSIC's hotQCD tables from `PATH` (an `EOS/hotQCD` directory of a MUSIC or X-SCAPE build, or one of its `.dat` files) instead of downloading them; a table not found there is downloaded |
| `--no-eos` | neither download nor copy them |
| `--kernel NAME` | register a Jupyter kernel `NAME` for the venv (in `~/.local/share/jupyter`) |
| `--check DIR` | at the end, open the production files in `DIR` |

PyJetscape is installed editable (`pip install -e contribs/PyJetscape --no-deps`), so
`import jetscape` works from anywhere and follows this checkout. `pyglacier.HAS_CORE` is
`False` in the venv; that is expected, and every reader works without the core.

## With ROOT

ROOT isn't needed: `glacier-to-root` falls back to uproot, and the ntuples it writes hold
the same hadrons. With PyROOT, `glacier-to-root` writes with ROOT by default
(`--writer auto`), which is needed for `--bits-p`/`--bits-x`. With ROOT itself, you also
get the `root` prompt, the browser and the macros of `analysis_root`. A venv only
sees ROOT when it is made **from the Python that ROOT was built for**, with
`--system-site-packages`. There are two ways to get there.

### A. conda with ROOT, then the venv script (recommended)

conda provides ROOT and its Python, and the venv adds everything else on top. The venv
reuses what the conda env already has, such as its numpy, so pip replaces nothing under
ROOT.

```bash
# 1. conda, once: Miniforge (conda-forge by default). Skip this if you already have conda.
curl -fLO "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p ~/miniforge3      # -b: doesn't edit ~/.bashrc
source ~/miniforge3/bin/activate                                   # conda in this shell
#    (`conda init` makes this permanent; it edits your shell's startup file)

# 2. an env with ROOT (ROOT >= 6.34 reads the RNTuple files glacier-to-root writes)
conda create -n root -c conda-forge "root>=6.34"
conda activate root

# 3. the venv, from this env's Python (python3 is now the env's)
cd glacier-analysis
env/setup_analysis_env.sh ~/.venvs/glacier_analysis_root --system-site-packages
```

`check_env.py`, which the script runs at the end, then prints `ok PyROOT 6.xx ... writes
with ROOT`. Afterwards:

```bash
source ~/.venvs/glacier_analysis_root/bin/activate      # PyROOT works from the venv alone
glacier-to-root /path/to/out -j 4                  # a command of the venv (pyglacier.h5_to_root)

conda activate root                                # the root prompt and compiled macros
root -l -b -q 'analysis_root/hadron_distributions.C+("/path/to/out")'   # in the glacier-analysis clone
```

The macro needs `conda activate`: without it, ACLiC doesn't find the system headers
(`'assert.h' file not found`). PyROOT inside the venv doesn't need it. An existing venv can
be switched over by re-running the script with `--system-site-packages` from the activated
env. It must be a venv made from that env's Python, since `--system-site-packages` shows the
packages of the venv's own base Python.

The ROOT C++ notebooks (`analysis_root/*.ipynb`) run in the conda env too: ROOT's C++ kernel
is installed there, not in the venv. It needs Jupyter and `metakernel` in that env
(`conda install -c conda-forge notebook metakernel`), then `root --notebook`. Not tested on
this route.

The same works with any other ROOT that has PyROOT (LCG/CVMFS, Homebrew, a source build).
Make the venv from the `python3` that `import ROOT` works in:
`--python "$(which python3)" --system-site-packages`.

Tested on the GB10 (Linux aarch64) with an existing Miniconda env holding conda-forge
ROOT 6.36.06 and Python 3.14. The Miniforge installation in step 1 was not repeated here.
- The script made the venv in 22 s with a warm pip cache (1.2 GB). pip kept conda's numpy.
- `check_env.py --check` passed, including off-screen rendering.
- `glacier-to-root` wrote with ROOT, from the venv with no conda env active. The ntuples are
  identical to those uproot writes.
- `hadron_distributions.C+` ran on them in the activated env.
- Re-running on an isolated venv with `--system-site-packages` switched it over.

### B. One conda env with everything: `environment.yml`

```bash
cd glacier-analysis
conda env create -f env/environment.yml    # env "glacier_analysis"
conda activate glacier_analysis
python env/check_env.py /path/to/out
```

Everything available on conda-forge comes from conda-forge. pip adds only the scikit-hep
`fastjet` and PyJetscape (editable). The EoS tables aren't part of it; add them with

```bash
mkdir -p "$CONDA_PREFIX/share/music_eos/hotQCD"
for t in binary SMASH_binary; do                         # EOS 9 and EOS 91
  curl -fL -o "$CONDA_PREFIX/share/music_eos/hotQCD/hrg_hotqcd_eos_$t.dat" \
    https://api.bitbucket.org/2.0/repositories/wayne_state_nuclear_theory/hotqcd/src/main/hrg_hotqcd_eos_$t.dat
done
conda env config vars set MUSIC_EOS_TABLE="$CONDA_PREFIX/share/music_eos/hotQCD/hrg_hotqcd_eos_binary.dat"
conda activate glacier_analysis                               # again, to pick up the variable
```

**`environment.yml` has not been tested yet**; A is the tested way. Its package list
duplicates PyJetscape's extras, so a change to one needs the same change in the other.

## Remote files: Google Cloud Storage and Pelican/OSDF

For productions kept in a Google Cloud Storage bucket or in a Pelican federation such as the
OSDF, the venv has the Python interfaces: pelicanfs always, gcsfs and `google-cloud-storage`
with `--with-gcs`:

```bash
env/setup_analysis_env.sh --with-gcs      # pelicanfs + the GCS interfaces
```

Both are [fsspec](https://filesystem-spec.readthedocs.io) file systems, so the URLs work
wherever fsspec does. `check_env.py --remote-test` reads one public object from each (the
setup script does that unless both are left out). On an existing venv, re-run the script
(with `--with-gcs` for GCS). The conda env of `environment.yml` has pelicanfs; for GCS, run
`pip install "gcsfs>=2024.2" "google-cloud-storage>=2.0"` in it.

**Reading files in place.** uproot takes the URL directly; h5py takes the file object
fsspec opens (with `hdf5plugin` imported for Blosc). Only the chunks read travel over the
network:

```python
import fsspec, h5py, hdf5plugin, uproot

# ROOT files of glacier-to-root
events = uproot.open("gs://BUCKET/campaign/AuAu_0_10_jet_c1_0001_hadrons.root")["events"]
bulk = uproot.open("osdf:///NAMESPACE/campaign/AuAu_0_10_jet_c1_0001_hadrons.root")["bulk_jet"]

# HDF5 files: pair, particlize and hadron files
with fsspec.open("gs://BUCKET/campaign/AuAu_0_10_jet_c1_0001.h5", "rb") as fo, \
        h5py.File(fo, "r") as f:
    e_last = f["arr"][0, 0, :, :, :, -1]
```

**Whole campaigns, for the repo's tools.** `HadronFileReader`, `glacier-to-root`, the
`analysis/` scripts and the Visualization scripts take local paths. Copy the files first,
optionally only what the analysis reads:

```python
import fsspec

fs = fsspec.filesystem("gs")                  # or "osdf"
fs.get("BUCKET/campaign/*_hadrons_*.h5", "out/")          # hadron files
fs.get("BUCKET/campaign/*_particlize.h5", "out/")         # HadronFileReader needs these too
```

The command-line tools do the same: `gcloud storage cp -r gs://BUCKET/campaign out/`, and
`pelican object get osdf:///NAMESPACE/campaign/FILE out/`.
[`utils/remote_transfer`](https://github.com/glacier-hic/glacier/blob/main/tools/remote_transfer/README.md) has two command-line tools for
whole production directories, single files or patterns: `js_gcs.py` for a GCS bucket (with
a service-account key) and `js_osdf.py` for a Pelican/OSDF namespace (pelicanfs, with a
token). Both pick files by kind (`--what pair|h5|root|all`), skip the files already there,
and run in an environment of their own.

**Credentials.**
- **GCS:** gcsfs and `google-cloud-storage` use Google's default credentials: those of
  `gcloud auth application-default login`, or a service-account key in
  `GOOGLE_APPLICATION_CREDENTIALS`. A public bucket needs none:
  `fsspec.filesystem("gs", token="anon")`, `storage.Client.create_anonymous_client()`.
- **Pelican/OSDF:** public namespaces need no token. For a protected one, pelicanfs takes a
  bearer token from `BEARER_TOKEN` or the file in `BEARER_TOKEN_FILE`, from the WLCG default
  token location, from `TOKEN`, or from HTCondor's credentials, in that order. It can also be
  passed explicitly: `fsspec.filesystem("osdf", headers={"Authorization": "Bearer " + tok})`.
  With the `pelican` binary on `PATH`, pelicanfs can also get one through OAuth.

Tested 2026-09-30 on the GB10 with gcsfs 2026.8.1, google-cloud-storage 3.15.1 and
pelicanfs 1.4.1:
- a public GCS bucket listed anonymously with gcsfs and with `google-cloud-storage`; without
  credentials gcsfs falls back to anonymous access, with a warning;
- a public OSDF object read, and a glob over its directory, with pelicanfs;
- uproot's reads over `gs://` and `osdf://` (on public files that aren't ROOT files, so it
  stopped at their first bytes), and h5py with Blosc through an fsspec file object.

Not tested: our own productions in a bucket or a namespace, a whole remote ROOT file, and
credentials.

## MUSIC's EoS table

The pair files store the energy density, not the temperature. `jet_wake.ipynb` (freeze-out
contours, Mach angle), `analysis/wake_observables.py`, `wake_hadrons.py` and the
Visualization scripts (freeze-out isosurface) convert e → T with MUSIC's hotQCD table of the
file's EOS, which the files name in `eos` and `eos_kind`: EOS 9 (`hrg_hotqcd_eos_binary.dat`,
UrQMD hadron list, the older files) or EOS 91 (`hrg_hotqcd_eos_SMASH_binary.dat`, SMASH
hadron list, the current productions). Normally these tools find the table in the producing
X-SCAPE build, but in this venv there is none. So the setup script downloads both tables
(3.2 MB each) into `VENV/share/music_eos/hotQCD`, from the same place as MUSIC's
`EOS/download_hotQCD.sh`, and checks their md5. It then sets `MUSIC_EOS_TABLE` to the EOS 9
file, in `VENV/bin/activate` and in the `--kernel` kernel spec; the tools take the table of
the file's EOS from that file's directory. A venv made before 2026-10-29 has only the EOS 9
table: re-run the setup script to add the other.
Without the table, the visualization uses a conformal EoS and prints a warning,
`jet_wake.ipynb` skips the contours, and `wake_*.py` stop and ask for `--eos`.

## Jupyter

```bash
source ~/.venvs/glacier_analysis/bin/activate
cd "$(python -c 'from pyglacier import paths; print(paths.examples_dir())')/analysis"
jupyter notebook jet_wake.ipynb                    # GLACIER's examples/analysis, in the venv's clone
```

The notebooks name the kernel they were saved with (`js_fno`, `fno_env_mlx`, …). If Jupyter
asks, choose `Python 3 (ipykernel)`: started from the activated venv, that is the venv. If you
use a Jupyter elsewhere (VS Code, JupyterLab of another env), register the venv with
`--kernel glacier_analysis` and choose that. `jet_wake.ipynb` reads
`../../production/prod_jet/out/` by default, the analysis notebooks `out/`. Point them
elsewhere with `WAKE_H5=/path/to/<stem>.h5` (`jet_wake.ipynb`) or `HADRON_DIR=/path/to/out`
(`analysis/*.ipynb`).

## Headless machines

The visualization renders off-screen (`--movie`, `--vtk-dir`). `check_env.py` tests that it
works. With the current wheels (pyvista 0.49, vtk 9.7), rendering worked without a display on
the GB10. If it fails on another machine, run under `xvfb-run` (Linux, `apt install xvfb`).

## Tested

Tested 2026-09-29 on the GB10 (Linux aarch64), with the system Python 3.12 and none of
conda, X-SCAPE or ROOT on the path. Both venvs were fresh; the first has no FastHydro, the
second was made with `--uv --no-viz --with-fasthydro --kernel`. Everything was then run
again on the updated venvs.
- `setup_analysis_env.sh --check` on the seed-1 `out/` made a 1.6 GB venv. The `--uv` install took 10 s from
  a warm uv cache.
- `glacier-to-root` converted the seed-1 production.
- `jet_wake.ipynb`, `analysis/tutorials/hadron_distributions.ipynb`, `jet_fastjet.ipynb` and
  `jet_fastjet_awkward.ipynb` ran through with `jupyter nbconvert --execute`.
- `analysis/jet_edep_balance_check.py` and `wake_observables.py` ran.
- `hydro_jet_particles_pyvista.py --movie` and `wake_pyvista.py --movie` wrote their movies
  off-screen, without a display. T came from the downloaded table.
- `pytest contribs/Visualization/tests` passed (45).

`analysis/wake_hadrons.py` could not be tested on the seed-1 files. Their hadron files
predate `initiators/`, and it stops the same way in `js_fno`.
