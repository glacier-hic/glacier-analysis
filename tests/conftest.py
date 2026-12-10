"""glacier-analysis tests: the analysis folders on sys.path, and js-contrib's jetscape package and test
helpers (extras_campaign.py, test_particlize_h5.py, which make small synthetic production
files) from the js-contrib that analysis/js_contrib_paths.py finds: $JS_EXAMPLE's, else the
installed jetscape's.  With an installed package that has no tests (the pyglacier wheel),
$PYGLACIER_TESTS names the helpers' folder, a glacier checkout's tests/pyglacier."""

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))

from js_contrib_paths import pyjetscape_dir  # noqa: E402

# js-contrib: contribs/PyJetscape/{python,tests}; GLACIER (step 6): python/ and tests/pyglacier
_helpers = [Path(os.environ["PYGLACIER_TESTS"])] if os.environ.get("PYGLACIER_TESTS") else []
for _d in (pyjetscape_dir() / "python", pyjetscape_dir() / "tests" / "pyglacier", pyjetscape_dir() / "tests",
           *_helpers):
    if _d.is_dir() and str(_d) not in sys.path:
        sys.path.append(str(_d))
