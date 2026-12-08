"""Where js-contrib's production pieces are, seen from js-analysis.

The analyses read production files; a few also make them, with js-contrib's drivers, configs
and tools.  Those live in js-contrib's ``contribs/PyJetscape/example`` folder (or the copy the
Mac wheel installs).  It is found, in this order:

1. ``$JS_EXAMPLE``: that folder of a js-contrib checkout (or of an X-SCAPE tree's
   external_packages/js-contrib), e.g. ``JS_EXAMPLE=~/JetScape/X-SCAPE/external_packages/js-contrib/contribs/PyJetscape/example``;
2. the installed ``jetscape`` package's own (``jetscape.paths.examples_dir()``).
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
    return paths.examples_dir()


def pyjetscape_dir() -> Path:
    """js-contrib's contribs/PyJetscape (python/, tests/)."""
    return example_dir().parent


def contribs_dir() -> Path:
    """js-contrib's contribs (FastHydro, Visualization, ...)."""
    return pyjetscape_dir().parent
