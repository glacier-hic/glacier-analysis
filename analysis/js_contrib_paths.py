"""Where js-contrib's production pieces are, seen from js-analysis.

The analyses read production files; a few also make them, with js-contrib's drivers, configs
and tools.  Those live in js-contrib's ``contribs/PyJetscape/example`` folder (or the copy the
Mac wheel installs).  It is found, in this order:

1. ``$JS_EXAMPLE``: that folder of a js-contrib checkout (or of an X-SCAPE tree's
   external_packages/js-contrib), e.g. ``JS_EXAMPLE=~/JetScape/X-SCAPE/external_packages/js-contrib/contribs/PyJetscape/example``;
2. the installed ``jetscape`` package's own: ``paths.production_dir()`` in GLACIER (its
   production/), ``paths.examples_dir()`` up to js-contrib v1.9.

In GLACIER the drivers and configs are glacier's ``production/`` and the package glacier's
``python/``; ``$JS_EXAMPLE`` then names ``production/`` (env/use_tree.sh sets it).
"""

from __future__ import annotations

import os
from pathlib import Path


def example_dir() -> Path:
    """js-contrib's contribs/PyJetscape/example: the drivers (prod_*), config/, ..."""
    env = os.environ.get("JS_EXAMPLE")
    if env:
        return Path(env).expanduser().resolve()
    try:
        from jetscape import paths
    except ImportError as exc:
        raise RuntimeError("set $JS_EXAMPLE to js-contrib's contribs/PyJetscape/example, or "
                           "install jetscape (pyjetscape)") from exc
    return paths.production_dir() if hasattr(paths, "production_dir") else paths.examples_dir()


def pyjetscape_dir() -> Path:
    """js-contrib's contribs/PyJetscape (python/, tests/); in GLACIER the glacier checkout
    (python/, production/), the folder above production/."""
    return example_dir().parent


def contribs_dir() -> Path:
    """js-contrib's contribs (FastHydro, Visualization, ...)."""
    return pyjetscape_dir().parent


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
