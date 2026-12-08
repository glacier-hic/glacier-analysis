"""
tests/test_liquefier_in_2d.py

The study validation/liquefier_in_2d (the 2+1D wake against a 3D replay): its scripts import, and
its smooth Cooper-Frye integral in phi integrates to liquefier_frame_test's smooth_cf. Moved
here from js-contrib's tests/test_wake_2d.py with the study (GLACIER step 6).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT / "validation" / "liquefier_in_2d"


def test_liquefier_in_2d_scripts_import():
    import importlib.util
    d = STUDY
    for name in ("smooth_phi", "smooth2d", "compare", "ref3d"):
        spec = importlib.util.spec_from_file_location(f"_l2d_{name}", d / f"{name}.py")
        mod = importlib.util.module_from_spec(spec)
        sys.path.insert(0, str(d))
        spec.loader.exec_module(mod)
    assert len(mod.DPHI) == 24 if hasattr(mod, "DPHI") else True


def test_smooth_phi_integrates_to_smooth_cf():
    import importlib.util
    d = STUDY
    sys.path.insert(0, str(d))
    spec = importlib.util.spec_from_file_location("_l2d_sp", d / "smooth_phi.py")
    sp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sp)
    rng = np.random.default_rng(1)
    n = 200
    cells = np.zeros((n, 32))
    cells[:, 0] = rng.uniform(5, 9, n)
    cells[:, 1:3] = rng.normal(0, 4, (n, 2))
    cells[:, 3] = rng.normal(0, 0.5, n)
    cells[:, 4] = rng.uniform(0.1, 1, n)
    cells[:, 5:7] = rng.normal(0, 0.3, (n, 2))
    ux, uy = rng.normal(0, 0.6, (2, n))
    cells[:, 9], cells[:, 10] = ux, uy
    cells[:, 8] = np.sqrt(1 + ux ** 2 + uy ** 2)
    cells[:, 13] = 0.136
    phis = np.linspace(0, 2 * np.pi, 181)[:-1]
    s = sp.spectra_phi(cells, 0.3, phis, backend="numpy")
    sp.scf.Y_HALF, sp.scf.NY, sp.scf.PT_GRID = 1e-6, 1, sp.PT_GRID
    ref = sp.scf.spectra(cells, 0.3, backend="numpy")
    assert np.allclose(s.sum(-1) * (2 * np.pi / 180), ref, rtol=1e-10)
