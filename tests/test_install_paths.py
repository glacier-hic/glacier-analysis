"""The analysis venv's package list (env/requirements.txt) is js-contrib's pyjetscape[analysis]
extra: the venv, `pip install pyjetscape[analysis]` and the production image (which installs
this list) get the same packages.  Moved here from js-contrib's tests with the analyses."""

import tomllib
from pathlib import Path

import pytest
from js_contrib_paths import pyjetscape_dir

ROOT = Path(__file__).resolve().parents[1]


def test_analysis_extra_is_the_analysis_env_list():
    pyproject = pyjetscape_dir() / "pyproject.toml"
    if not pyproject.is_file():
        pytest.skip("no js-contrib checkout to compare with")
    extra = tomllib.loads(pyproject.read_text())["project"]["optional-dependencies"]["analysis"]
    req = ROOT / "env" / "requirements.txt"
    listed = [line.split("#")[0].strip() for line in req.read_text().splitlines()]
    assert extra == [x for x in listed if x]
