#!/usr/bin/env bash
# setup_analysis_env.sh -- a Python venv for analysing GLACIER's production output without
# X-SCAPE: the pair, particlize and hadron .h5 files, glacier-to-root and the ROOT files it
# writes (uproot, no ROOT), the analysis/ notebooks, and the Visualization scripts on the
# stored files (wake_pyvista.py, hydro_jet_particles_pyvista.py).
#
#   ./setup_analysis_env.sh [VENV_DIR] [options]      VENV_DIR default: ~/.venvs/glacier_analysis
#
#   (until GLACIER 1.1.0 the default was ~/.venvs/js_analysis: without VENV_DIR an existing
#   ~/.venvs/js_analysis is updated, when there is no ~/.venvs/glacier_analysis, so that no
#   second venv is made; give VENV_DIR to choose)
#
#   --python PY          interpreter for the venv (default: python3; needs >= 3.10).  Inside a
#                        conda env python3 is the env's: the venv then breaks when the env is
#                        removed -- run `conda deactivate` first, or --python /usr/bin/python3
#   --uv                 make the venv and install with uv (faster; `uv` must be on PATH)
#   --system-site-packages
#                        let the venv see the site-packages of the interpreter it is made
#                        from, e.g. PyROOT of a conda env with ROOT (run from that env, so
#                        python3 is its Python). glacier-to-root then writes with ROOT.
#   --no-viz             skip pyvista/vtk (PyJetscape's viz extra)
#   --no-pythia          skip Pythia 8 (PyJetscape's pythia extra: the pythia8mc wheel)
#   --with-fasthydro     also install FastHydro (jetscape-fasthydro), for FastHydro's own
#                        files and readers (fast_data, fasthydro.browse); not needed for the
#                        prod_jet files. The solver also needs `pip install torch`.
#   --with-gcs           also install the Google Cloud Storage interfaces: gcsfs (gs:// for
#                        fsspec, h5py and uproot) and google-cloud-storage
#                        (PyJetscape's gcs extra)
#   --no-pelican         ignored: pelicanfs (osdf:// and pelican:// for fsspec, h5py and
#                        uproot) is part of the analysis list (2026-11)
#   --eos-table PATH     copy MUSIC's hotQCD tables from PATH (a MUSIC/X-SCAPE EOS/hotQCD
#                        directory, or one of the .dat files) instead of downloading them; a
#                        table not found there is downloaded
#   --no-eos             neither download nor copy them (no e -> T: the visualization uses a
#                        conformal EoS, jet_wake.ipynb skips the contours, analysis/wake_*.py
#                        need --eos)
#   --glacier DIR        the GLACIER checkout whose pyglacier (the readers, python/) is installed,
#                        and glacier-contrib (FastHydro, Visualization) from its manifest
#                        (default: $GLACIER; else a clone of glacier at $GLACIER_REF, default
#                        main, kept in VENV_DIR/src/glacier)
#   --js-contrib DIR     js-contrib up to v1.9 (the package jetscape): not with this glacier-analysis,
#                        whose analyses import pyglacier; check out its tag v1.9 (js-analysis then) and
#                        run its setup_analysis_env.sh ($JS_CONTRIB the same)
#   --kernel NAME        also register a Jupyter kernel NAME for this venv (in ~/.local)
#   --check DIR          after installing, open the production files in DIR (check_env.py)
#   -h, --help           this text
#
# Re-running on an existing venv updates it (--system-site-packages switches it on for it). Nothing outside VENV_DIR is written, except the
# kernel spec with --kernel. The compiled pyjetscape_core is NOT needed; pyglacier.HAS_CORE
# is then False, and everything that reads files works.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"   # glacier-analysis/env
JSC_DIR="${JS_CONTRIB:-}"                               # js-contrib (up to v1.9): --js-contrib
GL_DIR="${GLACIER:-}"                                   # GLACIER: --glacier, $GLACIER
GL_REF="${GLACIER_REF:-main}"                           # or a clone at this ref

VENV=""                                  # default below: ~/.venvs/glacier_analysis
VENV_DEFAULT="$HOME/.venvs/glacier_analysis"
VENV_OLD="$HOME/.venvs/js_analysis"     # the default until GLACIER 1.1.0
PY=python3
PY_GIVEN=0
USE_UV=0
SYSSITE=0
VIZ=1
PYTHIA=1
FASTHYDRO=0
GCS=0
PELICAN=1
EOS=download
EOS_SRC=""
KERNEL=""
CHECK_DIR=""

usage() { sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; }
die()   { echo "setup_analysis_env: $*" >&2; exit 1; }

while [ $# -gt 0 ]; do
    case "$1" in
        --python)          PY="${2:?--python needs an interpreter}"; PY_GIVEN=1; shift 2 ;;
        --uv)              USE_UV=1; shift ;;
        --system-site-packages) SYSSITE=1; shift ;;
        --no-viz)          VIZ=0; shift ;;
        --no-pythia)       PYTHIA=0; shift ;;
        --with-fasthydro)  FASTHYDRO=1; shift ;;
        --with-gcs)        GCS=1; shift ;;
        --no-pelican)      echo "note: --no-pelican is ignored: pelicanfs is in the analysis list" >&2; shift ;;
        --with-pelican)    PELICAN=1; shift ;;   # the default; old command lines
        --eos-table)       EOS=copy; EOS_SRC="${2:?--eos-table needs a path}"; shift 2 ;;
        --no-eos)          EOS=none; shift ;;
        --js-contrib)      JSC_DIR="${2:?--js-contrib needs a directory}"; shift 2 ;;
        --glacier)         GL_DIR="${2:?--glacier needs a directory}"; shift 2 ;;
        --kernel)          KERNEL="${2:?--kernel needs a name}"; shift 2 ;;
        --check)           CHECK_DIR="${2:?--check needs a directory}"; shift 2 ;;
        -h|--help)         usage; exit 0 ;;
        -*)                die "unknown option $1 (see --help)" ;;
        *)                 VENV="$1"; shift ;;
    esac
done
[ -z "$JSC_DIR" ] || die "glacier-analysis's main runs on GLACIER (its analyses import pyglacier). For js-contrib up to v1.9 (the package jetscape): git checkout v1.9 in this clone (js-analysis then), then run its env/setup_analysis_env.sh with --js-contrib $JSC_DIR"
if [ -z "$VENV" ]; then
    if [ ! -e "$VENV_DEFAULT" ] && [ -x "$VENV_OLD/bin/python" ]; then
        VENV="$VENV_OLD"
        echo "note: updating your existing venv $VENV_OLD (the name until GLACIER 1.1.0; new" \
             "ones are $VENV_DEFAULT). To move: remove it and re-run, or give VENV_DIR." >&2
    else
        VENV="$VENV_DEFAULT"
    fi
fi

# ── the venv ────────────────────────────────────────────────────────────────────────────
command -v "$PY" >/dev/null || die "no interpreter '$PY' (use --python)"
if [ "$PY_GIVEN" = 0 ] && [ -n "${CONDA_PREFIX:-}" ] && [ "$SYSSITE" = 0 ] \
   && [ ! -x "$VENV/bin/python" ]; then
    case "$(command -v "$PY")" in
        "$CONDA_PREFIX"/*)
            echo "note: python3 is the conda env's ($CONDA_PREFIX): the venv breaks if that env is" \
                 "removed. Prefer 'conda deactivate' first, or --python /usr/bin/python3." >&2 ;;
    esac
fi
"$PY" -c 'import sys; sys.exit(sys.version_info < (3, 10))' \
    || die "$PY is Python $("$PY" -c 'import platform; print(platform.python_version())'); need >= 3.10"
if [ "$USE_UV" = 1 ]; then
    command -v uv >/dev/null || die "--uv given but uv is not on PATH"
fi

VENV="$(mkdir -p "$VENV" && cd "$VENV" && pwd)"
VENV_OPTS=()
[ "$SYSSITE" = 1 ] && VENV_OPTS=(--system-site-packages)
if [ -x "$VENV/bin/python" ]; then
    echo "==> updating the venv $VENV"
    if [ "$SYSSITE" = 1 ] && grep -q '^include-system-site-packages *= *false' "$VENV/pyvenv.cfg"; then
        echo "    switching on --system-site-packages (pyvenv.cfg)"
        sed -i.bak 's/^include-system-site-packages *= *false/include-system-site-packages = true/' \
            "$VENV/pyvenv.cfg" && rm -f "$VENV/pyvenv.cfg.bak"
    fi
elif [ "$USE_UV" = 1 ]; then
    echo "==> creating the venv $VENV (uv, $PY${VENV_OPTS[*]+, ${VENV_OPTS[*]}})"
    uv venv --python "$PY" ${VENV_OPTS[@]+"${VENV_OPTS[@]}"} "$VENV"
else
    echo "==> creating the venv $VENV ($PY${VENV_OPTS[*]+, ${VENV_OPTS[*]}})"
    "$PY" -m venv ${VENV_OPTS[@]+"${VENV_OPTS[@]}"} "$VENV" \
        || die "python -m venv failed; on Debian/Ubuntu install python3-venv, or use --uv"
fi
if [ "$SYSSITE" = 1 ]; then
    base="$(sed -n 's/^home *= *//p' "$VENV/pyvenv.cfg")"
    echo "    it sees the site-packages of the Python in $base"
fi
VPY="$VENV/bin/python"

# ── the readers: GLACIER's pyglacier (python/), or a js-contrib's PyJetscape (up to v1.9) ───
clone_at() {  # clone_at URL DIR REF: a clone kept up to date at REF (a branch, tag or commit)
    if [ ! -d "$2/.git" ]; then
        echo "==> cloning $1 into $2"
        git clone -q "$1" "$2"
    fi
    git -C "$2" fetch -q --tags origin
    git -C "$2" checkout -q "$3"
    git -C "$2" merge -q --ff-only "origin/$3" 2>/dev/null || true   # a branch
    echo "    $(basename "$2") at $3 ($(git -C "$2" rev-parse --short HEAD))"
}
if [ -n "$JSC_DIR" ]; then                                         # js-contrib (up to v1.9)
    CONTRIBS="$(cd "$JSC_DIR/contribs" && pwd)" || die "$JSC_DIR is not a js-contrib checkout"
    PKG="$CONTRIBS/PyJetscape"                                     # PyJetscape (jetscape.*)
    EXDIR="$PKG/example"
else                                                               # GLACIER
    if [ -z "$GL_DIR" ]; then
        GL_DIR="$VENV/src/glacier"
        clone_at https://github.com/glacier-hic/glacier.git "$GL_DIR" "$GL_REF"
    fi
    GL_DIR="$(cd "$GL_DIR" && pwd)"
    [ -f "$GL_DIR/glacier.lock.toml" ] || die "$GL_DIR is not a glacier checkout"
    PKG="$GL_DIR/python"                                           # pyglacier (+ the jetscape shim)
    EXDIR="$GL_DIR/production"
    # glacier-contrib (FastHydro, Visualization): where tools/glacier fetch puts it, by the
    # manifest's name for it: external/glacier-contrib from GLACIER 1.3 (component
    # glacier-contrib), X-SCAPE's external_packages/js-contrib before (component js-contrib)
    if grep -q '^\[components\.glacier-contrib\]' "$GL_DIR/glacier.lock.toml"; then
        CONTRIB_COMP=glacier-contrib; CONTRIBS="$GL_DIR/external/glacier-contrib/contribs"
    else
        CONTRIB_COMP=js-contrib; CONTRIBS="$GL_DIR/external/xscape/external_packages/js-contrib/contribs"
    fi
fi
glacier_contrib() {  # glacier-contrib at the manifest's commit, unless the checkout has it
    [ -z "$GL_DIR" ] || [ -d "$CONTRIBS" ] && return 0
    local c
    c=$(awk -v comp="$CONTRIB_COMP" '$0 == "[components." comp "]" {f = 1; next} /^\[/ {f = 0}
             f && /^commit/ {gsub(/"/, "", $3); print $3; exit}' "$GL_DIR/glacier.lock.toml")
    [ -n "$c" ] || die "no $CONTRIB_COMP commit in $GL_DIR/glacier.lock.toml"
    clone_at https://github.com/glacier-hic/glacier-contrib.git "$(dirname "$CONTRIBS")" "$c"
}

pip_install() {
    if [ "$USE_UV" = 1 ]; then uv pip install --python "$VPY" "$@"
    else "$VPY" -m pip install "$@"; fi
}

# ── packages ────────────────────────────────────────────────────────────────────────────
[ "$USE_UV" = 1 ] || "$VPY" -m pip install --upgrade --quiet pip

# The package lists are the package's extras (glacier's python/pyproject.toml; js-contrib's
# contribs/PyJetscape/pyproject.toml up to v1.9): analysis (Pelican/OSDF included) always, viz
# and gcs on request.  The production image and the Mac wheel install the same lists.  The
# package itself (pyglacier.*, also as jetscape.*: the HDF5 readers) is installed editable from
# that checkout, with them.
EXTRAS="analysis"
EXTRA=""
[ "$VIZ" = 1 ] && { EXTRAS+=",viz"; EXTRA+=" + visualization"; }
[ "$GCS" = 1 ] && { EXTRAS+=",gcs"; EXTRA+=" + Google Cloud Storage"; }
echo "==> installing the readers (editable, $PKG) and the analysis packages$EXTRA"
pip_install -e "$PKG[$EXTRAS]"
# analysis-only additions: what glacier-analysis needs beyond js-contrib's lists
if grep -qvE '^[[:space:]]*(#|$)' "$HERE/requirements_extra.txt" 2>/dev/null; then
    echo "==> glacier-analysis's own additions (requirements_extra.txt)"
    pip_install -r "$HERE/requirements_extra.txt"
fi

extra_list() {  # extra_list NAME: the requirements of the package's extra NAME, one per line
    "$VPY" - "$PKG/pyproject.toml" "$1" <<'PY'
import sys
try:
    import tomllib as toml
except ImportError:                       # Python 3.10: pip's own copy
    from pip._vendor import tomli as toml
with open(sys.argv[1], "rb") as fh:
    print("\n".join(toml.load(fh)["project"]["optional-dependencies"][sys.argv[2]]))
PY
}

# Pythia 8 (PyJetscape's pythia extra): its own step, wheels only and never fatal. pythia8mc
# 8.312.1 on Linux (wheels for x86_64, Python 3.9-3.13), 8.318.3 on Apple-silicon macOS >= 15
# (Python 3.9-3.14); elsewhere (Linux aarch64) it is skipped with a note instead of compiling
# from source: the readers then cannot decay base-level files, use the production container. Skipped as
# well where a pythia8 Python module is already there (for example a JETSCAPE or X-SCAPE build
# with Pythia's Python interface, with --system-site-packages): two Pythias in one prefix share
# share/Pythia8.
# The Mac wheel (xscape-macos) is not such a case: it bundles the C++ Pythia (8.310 in version
# 1.5, libpythia8.dylib inside the xscape package, with its own xmldoc there) and has no Python
# module, so this step tries the wheel. A pythia8mc wheel installs beside it without overwriting
# anything (its data go to <venv>/share/Pythia8), but `import jetscape` sets PYTHIA8DATA to the
# bundled xmldoc: give a pythia8mc Pythia its own xmldoc path in the same process (Pythia
# refuses an xmldoc of another version).
if [ "$PYTHIA" = 1 ]; then
    if "$VPY" -c "import pythia8" 2>/dev/null; then
        echo "==> Pythia 8: a pythia8 module is already in this environment; not installing pythia8mc"
    else
        echo "==> installing Pythia 8 (pythia8mc)"
        extra_list pythia > "$VENV/.pythia_requirements.txt"
        pip_install --only-binary pythia8mc -r "$VENV/.pythia_requirements.txt" \
            || echo "setup_analysis_env: note: no pythia8mc wheel for this platform/Python; Pythia 8 skipped (--no-pythia silences this). Without it the readers cannot decay base-level files (read them as stored, or use the production container)" >&2
    fi
fi


# ── fastjet: the wheel's own libraries ──────────────────────────────────────────────────
# The fastjet wheel finds its bundled libfastjet*.so / libsiscone*.so by RUNPATH ($ORIGIN),
# which LD_LIBRARY_PATH beats: with another FastJet in, e.g., /usr/local/lib (a JETSCAPE
# build) libfastjetcontribfragile.so gets that libfastjet and fails to load ("undefined
# symbol ..._ensure_valid_rap_phi"). A .pth file loads the wheel's copies first at every
# interpreter start (shell, Jupyter kernel, scripts), when LD_LIBRARY_PATH is set on Linux;
# the later lookups by soname then reuse them. Nothing else on LD_LIBRARY_PATH changes.
echo "==> pinning fastjet to the libraries of its wheel (.pth preload)"
"$VPY" - <<'PY'
import os, sysconfig
site = sysconfig.get_paths()["purelib"]
open(os.path.join(site, "_js_analysis_fastjet_preload.py"), "w").write('''\
"""Written by setup_analysis_env.sh: load the fastjet wheel's bundled libraries before an
LD_LIBRARY_PATH entry with another FastJet can shadow them (LD_LIBRARY_PATH beats RUNPATH)."""
import os
import sys


def _preload():
    if not sys.platform.startswith("linux") or not os.environ.get("LD_LIBRARY_PATH"):
        return
    import ctypes
    here = os.path.dirname(os.path.abspath(__file__))
    for sub in ("lib64", "lib"):
        libdir = os.path.join(here, "fastjet", sub)
        if os.path.isfile(os.path.join(libdir, "libfastjet.so")):
            break
    else:
        return
    # dependency order: each one's fastjet/siscone NEEDED entries are already loaded
    for name in ("libsiscone.so", "libsiscone_spherical.so", "libfastjet.so",
                 "libfastjettools.so", "libfastjetplugins.so", "libfastjetcontribfragile.so"):
        path = os.path.join(libdir, name)
        if os.path.isfile(path):
            ctypes.CDLL(path)


try:
    _preload()
except Exception:  # noqa: BLE001 -- never break interpreter start; check_env.py reports it
    pass
''')
open(os.path.join(site, "_js_analysis_fastjet_preload.pth"), "w").write(
    "import _js_analysis_fastjet_preload\n")
PY

# glacier-contrib: the Visualization scripts (with the viz packages) and FastHydro
if [ "$VIZ" = 1 ] || [ "$FASTHYDRO" = 1 ]; then glacier_contrib; fi
if [ "$FASTHYDRO" = 1 ]; then
    echo "==> installing FastHydro (editable, $CONTRIBS/FastHydro)"
    pip_install -e "$CONTRIBS/FastHydro[viz]"
fi

# ── MUSIC's hotQCD EoS tables ───────────────────────────────────────────────────────────
# MUSIC pair files store e, not T. jet_wake.ipynb, analysis/wake_*.py and the visualization
# convert e -> T with the hotQCD table of the file's EOS: EOS 9 (UrQMD hadron list, the
# older files) or EOS 91 (SMASH hadron list, the current productions). Both go into one
# directory; $MUSIC_EOS_TABLE names the EOS 9 file, and the tools that pick the table by the
# file's EOS look for the other one next to it. Same source as MUSIC's EOS/download_hotQCD.sh.
EOS_DIR="$VENV/share/music_eos/hotQCD"
EOS_NAMES="hrg_hotqcd_eos_binary.dat hrg_hotqcd_eos_SMASH_binary.dat"
EOS_URL="https://api.bitbucket.org/2.0/repositories/wayne_state_nuclear_theory/hotqcd/src/main"

md5_of() { "$VPY" -c 'import hashlib,sys; print(hashlib.md5(open(sys.argv[1],"rb").read()).hexdigest())' "$1"; }
eos_md5() {
    case "$1" in
        hrg_hotqcd_eos_binary.dat)       echo 9ac35d8387c442d168a5ca93a7864dca ;;
        hrg_hotqcd_eos_SMASH_binary.dat) echo 4a7a8e0ae2b957bfe38c53cfde122144 ;;
    esac
}

# install_eos NAME: copy (--eos-table) or download one table into EOS_DIR, md5-checked
install_eos() {
    local name="$1" table="$EOS_DIR/$1" md5 got=0 src
    md5="$(eos_md5 "$name")"
    if [ -f "$table" ] && [ "$(md5_of "$table")" = "$md5" ]; then return 0; fi
    if [ "$EOS" = copy ]; then
        src="$EOS_SRC"
        if [ -d "$src" ]; then src="$src/$name"
        elif [ "$(basename "$src")" != "$name" ]; then src="$(dirname "$src")/$name"; fi
        if [ -f "$src" ]; then cp -L "$src" "$table.part" && got=1
        else echo "  [!] no $name at $EOS_SRC: downloading it"; fi
    fi
    if [ "$got" = 0 ]; then
        echo "==> downloading MUSIC's $name (3.2 MB)"
        curl -fsSL -o "$table.part" "$EOS_URL/$name" && got=1 || echo "  [!] the download of $name failed"
    fi
    if [ "$got" = 1 ] && [ "$(md5_of "$table.part")" = "$md5" ]; then
        mv "$table.part" "$table"; rm -f "$table.part"; return 0
    fi
    [ "$got" = 1 ] && echo "  [!] $name has the wrong checksum; not installed"
    rm -f "$table.part"
    return 1
}

eos_ok=0
EOS_TABLE=""
if [ "$EOS" != none ]; then
    mkdir -p "$EOS_DIR"
    for name in $EOS_NAMES; do
        if install_eos "$name"; then
            eos_ok=1
            [ -z "$EOS_TABLE" ] && EOS_TABLE="$EOS_DIR/$name"    # the EOS 9 file when it's there
        fi
    done
    [ -f "$EOS_DIR/hrg_hotqcd_eos_SMASH_binary.dat" ] \
        || echo "  [!] no EOS 91 table: current pair files (EOS 91) get no e -> T"
fi

# export it from bin/activate; the block is rewritten on every run
MARK="# js_analysis: MUSIC_EOS_TABLE"     # the name of before 1.1.0, kept: it finds the line in older venvs
"$VPY" - "$VENV/bin/activate" "$MARK" <<'PY'
import sys
path, mark = sys.argv[1], sys.argv[2]
lines = open(path).read().split("\n")
out, i = [], 0
while i < len(lines):
    if lines[i] == mark:
        i += 2                                  # the mark and its export line
        continue
    out.append(lines[i])
    i += 1
while out and out[-1] == "":
    out.pop()
open(path, "w").write("\n".join(out) + "\n")
PY
if [ "$eos_ok" = 1 ]; then
    printf '\n%s\nexport MUSIC_EOS_TABLE="%s"\n' "$MARK" "$EOS_TABLE" >> "$VENV/bin/activate"
else
    echo "  [!] no MUSIC EoS table: no e -> T for the pair files (see --eos-table)"
fi

# ── Jupyter kernel ──────────────────────────────────────────────────────────────────────
if [ -n "$KERNEL" ]; then
    echo "==> registering the Jupyter kernel '$KERNEL'"
    KENV=()
    [ "$eos_ok" = 1 ] && KENV=(--env MUSIC_EOS_TABLE "$EOS_TABLE")
    "$VPY" -m ipykernel install --user --name "$KERNEL" \
        --display-name "Python ($KERNEL)" ${KENV[@]+"${KENV[@]}"}
fi

# ── check ───────────────────────────────────────────────────────────────────────────────
echo "==> checking the environment"
CHECK_ARGS=()
[ -n "$CHECK_DIR" ] && CHECK_ARGS=("$CHECK_DIR")
[ "$GCS" = 1 ] || [ "$PELICAN" = 1 ] && CHECK_ARGS+=(--remote-test)   # one public read each
( [ "$eos_ok" = 1 ] && export MUSIC_EOS_TABLE="$EOS_TABLE"; "$VPY" "$HERE/check_env.py" ${CHECK_ARGS[@]+"${CHECK_ARGS[@]}"} )

cat <<EOF

Done. Use it with

    source $VENV/bin/activate
    cd $EXDIR/prod_jet
    glacier-to-root out -j 4                         # hadron files -> ROOT (uproot)
    python $HERE/check_env.py out     # open a production directory
    jupyter notebook $EXDIR/../examples/analysis/jet_wake.ipynb
EOF
[ "$VIZ" = 1 ] && [ -d "$CONTRIBS/Visualization" ] && cat <<EOF
    cd $CONTRIBS/Visualization
    python hydro_jet_particles_pyvista.py --file <out>/<stem>.h5 --movie jet_particles.mp4
    python wake_pyvista.py --file <out>/<stem>.h5 --movie wake.mp4
EOF
true
