"""The analysis venv installs js-contrib's lists: env/setup_analysis_env.sh asks for PyJetscape's
extras analysis, viz, gcs and pythia, so js-contrib's pyproject.toml must define them (the
production image and the Mac wheel install the same extras).  glacier-analysis's own additions are
env/requirements_extra.txt."""

import re
import tomllib
from pathlib import Path

import pytest
from js_contrib_paths import pyjetscape_dir

ROOT = Path(__file__).resolve().parents[1]
SETUP = ROOT / "env" / "setup_analysis_env.sh"


def test_analysis_extra_is_the_analysis_env_list():
    pyproject = pyjetscape_dir() / "pyproject.toml"            # js-contrib's contribs/PyJetscape
    if not pyproject.is_file():
        pyproject = pyjetscape_dir() / "python" / "pyproject.toml"   # GLACIER: python/ (pyglacier)
    if not pyproject.is_file():
        pytest.skip("no js-contrib checkout to compare with")
    extras = tomllib.loads(pyproject.read_text())["project"]["optional-dependencies"]
    script = SETUP.read_text()
    asked = set(re.findall(r'EXTRAS\+?="?,?([a-z]+)', script)) | set(
        re.findall(r"extra_list ([a-z]+)", script))
    assert asked >= {"analysis", "viz", "gcs", "pythia"}, asked
    assert asked <= set(extras), f"setup_analysis_env.sh asks for {sorted(asked - set(extras))}"
    assert any(x.startswith("pelicanfs") for x in extras["analysis"])
