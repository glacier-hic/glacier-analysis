"""analysis/common -- what the analyses of several folders share (GLACIER plan step 4(a)): the
decay level of the hadrons read and its passing to worker processes (decay.py), the R_AA
analyses' inputs and stitching rule (inputs.py, stitch_rule.py), conventions (defaults.py) and
the weighted statistics (hstat.py) and the jet prescriptions (jets.py: the hole subtraction,
the leading track, the hard partons and the quark/gluon tag; GLACIER step 5).  The generic parts
live in js-contrib's ``jetscape`` package: hadrons_h5 (read_units, unit_momenta, CHARGED_ABS,
the oversample layout), kinematics, stitching and anti-kT (jets.antikt).

Importing it puts js-contrib's PyJetscape python/ first on sys.path when it is not there
(js_contrib_paths: $JS_EXAMPLE, or the installed jetscape package's) and checks that this
jetscape has those modules (js-contrib main from 2026-12-08, v1.9).

    sys.path.insert(0, str(<analysis>))      # the scripts do this
    from common import decay as D
"""
from __future__ import annotations

import sys
from pathlib import Path

_ANALYSIS = Path(__file__).resolve().parents[1]
if str(_ANALYSIS) not in sys.path:
    sys.path.insert(0, str(_ANALYSIS))


def _jetscape_on_path():
    """js-contrib's PyJetscape python/ (where js_contrib_paths finds js-contrib) first on
    sys.path, as oo_bias.py did before reading: the jetscape of the same js-contrib whose
    drivers made the data."""
    try:
        from js_contrib_paths import pyjetscape_dir
        py = pyjetscape_dir() / "python"
    except Exception:        # no js-contrib found: an installed jetscape may still do
        return
    if (py / "jetscape").is_dir() and str(py) not in sys.path:
        sys.path.insert(0, str(py))


_jetscape_on_path()

try:
    import jetscape.hadrons_h5 as _H
    _NEW = hasattr(_H, "read_units")
    from jetscape import jets as _J, kinematics as _K, stitching as _S  # noqa: E401,F401
except ImportError:
    _NEW = False
if not _NEW:
    try:
        import jetscape as _js
        _where = Path(_js.__file__).parent
    except ImportError:
        _where = "nowhere (not importable)"
    raise SystemExit("js-analysis needs js-contrib with jetscape.hadrons_h5.read_units and the "
                     "modules jetscape.kinematics, jets and stitching (js-contrib main from "
                     f"2026-12-08, v1.9 on); the jetscape found is {_where}.  Point $JS_EXAMPLE "
                     "or env/use_tree.sh at such a js-contrib, or update it.")
