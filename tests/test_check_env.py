"""env/check_env.py: the minimum GLACIER version the analyses need (README.md, "Versions")."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def check_env():
    spec = importlib.util.spec_from_file_location("check_env", ROOT / "env" / "check_env.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("v, status", [
    ("1.1.0", "ok"), ("1.2.0", "ok"), ("2.0.0", "ok"),
    ("git v1.1.0-15-g5503b3b", "ok"), ("git v1.1.0-3-gabc1234-dirty", "ok"),
    ("1.0.0", "fail"), ("0.9.3", "fail"),
    ("git v1.0.0-40-gdeadbee", "warn"),        # past an older tag: may have the readers
    ("git 12f330d", "warn"), ("unknown", "warn"),
])
def test_glacier_version_check(check_env, v, status):
    assert check_env.glacier_version_check(v, "1.1.0")[0] == status


def test_minimum_is_a_release(check_env):
    assert check_env._release(check_env.MIN_GLACIER) is not None
