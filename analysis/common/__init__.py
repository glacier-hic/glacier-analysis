"""analysis/common -- what the analyses of several folders share (GLACIER plan step 4(a)): the
decay level of the hadrons read and its passing to worker processes (decay.py), the R_AA
analyses' inputs and stitching rule (inputs.py, stitch_rule.py), conventions (defaults.py) and
the weighted statistics (hstat.py) and the jet prescriptions (jets.py: the hole subtraction,
the leading track, the hard partons and the quark/gluon tag; GLACIER step 5).  The generic parts
live in GLACIER's ``pyglacier`` package: hadrons_h5 (read_units, unit_momenta, CHARGED_ABS,
the oversample layout), kinematics, stitching and anti-kT (jets.antikt).

Importing it puts the glacier checkout's python/ first on sys.path when it is not there
(js_contrib_paths: $JS_EXAMPLE, or the installed package's) and checks that this pyglacier
has those modules.  js-analysis's tag v1.9 is the one for js-contrib v1.9 (``jetscape``).

    sys.path.insert(0, str(<analysis>))      # the scripts do this
    from common import decay as D
"""
from __future__ import annotations

import sys
from pathlib import Path

_ANALYSIS = Path(__file__).resolve().parents[1]
if str(_ANALYSIS) not in sys.path:
    sys.path.insert(0, str(_ANALYSIS))


def _package_on_path():
    """The glacier checkout's python/ (where js_contrib_paths finds the drivers) first on
    sys.path: the pyglacier of the same checkout whose drivers made the data."""
    try:
        from js_contrib_paths import pyjetscape_dir
        py = pyjetscape_dir() / "python"
    except Exception:        # no checkout found: an installed pyglacier may still do
        return
    if (py / "pyglacier").is_dir() and str(py) not in sys.path:
        sys.path.insert(0, str(py))


_package_on_path()

try:
    import pyglacier.hadrons_h5 as _H
    _NEW = hasattr(_H, "read_units")
    from pyglacier import jets as _J, kinematics as _K, stitching as _S  # noqa: E401,F401
except ImportError:
    _NEW = False
if not _NEW:
    try:
        import pyglacier as _js
        _where = Path(_js.__file__).parent
    except ImportError:
        _where = "nowhere (not importable)"
    raise SystemExit("glacier-analysis needs GLACIER's pyglacier (hadrons_h5.read_units, kinematics, "
                     f"jets, stitching); the pyglacier found is {_where}.  Activate GLACIER's js_fno "
                     "(its install script installs pyglacier), point $JS_EXAMPLE or "
                     "env/use_tree.sh at a glacier checkout, or install pyglacier "
                     "(env/setup_analysis_env.sh).  For js-contrib v1.9 (the package jetscape) "
                     "use js-analysis's tag v1.9.")
