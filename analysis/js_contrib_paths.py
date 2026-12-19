"""Where GLACIER's production pieces are, seen from glacier-analysis.

The analyses read production files; a few also make them, with GLACIER's drivers, configs and
tools: a glacier checkout's ``production/`` (or the copy ``glacier-examples`` makes, or the
installed tree's).  It is found, in this order:

1. ``$JS_EXAMPLE``: that folder, e.g. ``JS_EXAMPLE=~/glacier/production`` (env/use_tree.sh
   sets it);
2. the installed package's own: ``pyglacier.paths.production_dir()``.

The names are js-contrib's (up to v1.9 these were its ``contribs/PyJetscape/example`` and the
package ``jetscape``): js-analysis's tag ``v1.9`` is the one for js-contrib v1.9.
"""

from __future__ import annotations

import os
from pathlib import Path


def example_dir() -> Path:
    """GLACIER's production/: the drivers (prod_*), config/, ..."""
    env = os.environ.get("JS_EXAMPLE")
    if env:
        return Path(env).expanduser().resolve()
    try:
        from pyglacier import paths
    except ImportError as exc:
        raise RuntimeError("set $JS_EXAMPLE to a glacier checkout's production/, or install "
                           "pyglacier (js-analysis's tag v1.9 is the one for js-contrib v1.9)") from exc
    return paths.production_dir()


def pyjetscape_dir() -> Path:
    """The glacier checkout (python/: pyglacier; production/; tests/), the folder above
    production/ (js-contrib's contribs/PyJetscape up to v1.9, hence the name)."""
    return example_dir().parent


def contribs_dir() -> Path:
    """glacier-contrib's contribs/ (FastHydro, Visualization, ...): where tools/glacier fetch
    and env/setup_analysis_env.sh put it, external/glacier-contrib in a glacier checkout from
    1.3 on, external/xscape/external_packages/js-contrib up to 1.2; js-contrib's contribs/ up
    to v1.9."""
    root = pyjetscape_dir()
    for fetched in (root / "external" / "glacier-contrib" / "contribs",
                    root / "external" / "xscape" / "external_packages" / "js-contrib" / "contribs"):
        if fetched.is_dir():
            return fetched
    return root.parent


def tutorials_dir() -> Path:
    """js-contrib's tutorials/ (their shared data, e.g. pyjetscape/_common/eos_hotqcd_91.npz):
    next to contribs/ in a js-contrib checkout; in a GLACIER tree glacier/tutorials, else the
    js-contrib that tree fetched (external/xscape/external_packages/js-contrib)."""
    pyj = pyjetscape_dir()
    cands = [pyj.parents[1] / "tutorials",                                    # js-contrib
             pyj / "tutorials",                                               # GLACIER
             pyj / "external" / "xscape" / "external_packages" / "js-contrib" / "tutorials",
             pyj.parent / "tutorials",                                        # GLACIER, step 5
             pyj.parent / "external" / "xscape" / "external_packages" / "js-contrib" / "tutorials"]
    return next((c for c in cands if c.is_dir()), cands[0])
