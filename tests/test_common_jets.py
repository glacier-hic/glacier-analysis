"""
tests/test_common_jets.py

analysis/common/jets.py: the jet prescriptions the analyses share (the hole subtraction, the
leading track, the hard partons, the holes and their partners, the quark/gluon tag), moved
here from js-contrib's jetscape.jets with their tests (GLACIER step 5); anti-kT stays the
package's and is re-exported.
"""
from __future__ import annotations

import sys
from pathlib import Path

import h5py
import numpy as np

ANALYSIS = Path(__file__).resolve().parents[1] / "analysis"
sys.path.insert(0, str(ANALYSIS))

from common import jets as J  # noqa: E402
from pyglacier import kinematics as K  # noqa: E402


def test_antikt_is_the_packages():
    import pyglacier.jets
    assert J.antikt is pyglacier.jets.antikt


def _jets_and_negatives(rng, nev=6, nj=20, nneg=60):
    je = np.sort(rng.integers(0, nev, nj))
    jeta, jphi = rng.uniform(-1, 1, nj), rng.uniform(-np.pi, np.pi, nj)
    jx, jy = rng.normal(0, 20, nj), rng.normal(0, 20, nj)
    neg = np.column_stack([rng.integers(0, nev, nneg), rng.normal(0, 3, (nneg, 4))])
    neg[:, 1] = np.abs(neg[:, 1]) + np.sqrt((neg[:, 2:] ** 2).sum(1))
    return je, jeta, jphi, jx, jy, neg


def test_subtract_negatives_is_the_loop():
    rng = np.random.default_rng(5)
    je, jeta, jphi, jx, jy, neg = _jets_and_negatives(rng)
    _, neta, nphi = K.pt_eta_phi(neg[:, 1:5])
    sx, sy = np.zeros(len(je)), np.zeros(len(je))
    for i in range(len(je)):
        q = neg[:, 0].astype(int) == je[i]
        inside = np.hypot(neta[q] - jeta[i], K.delta_phi(nphi[q], jphi[i])) < 0.6
        sx[i], sy[i] = neg[q][inside, 2].sum(), neg[q][inside, 3].sum()
    for frac in (1.0, J.CHARGED_FRAC):
        got = J.subtract_negatives(je, jeta, jphi, jx, jy, neg, 0.6, frac)
        assert np.allclose(got, np.hypot(jx - frac * sx, jy - frac * sy), rtol=1e-12)
    assert np.array_equal(J.subtract_negatives(je, jeta, jphi, jx, jy, neg[:0], 0.6),
                          np.hypot(jx, jy))


def test_has_leading_track_is_the_loop():
    rng = np.random.default_rng(6)
    je, jeta, jphi = rng.integers(0, 5, 15), rng.uniform(-1, 1, 15), rng.uniform(-np.pi, np.pi, 15)
    ev, pt = rng.integers(0, 5, 300), rng.exponential(3, 300)
    eta, phi = rng.uniform(-1, 1, 300), rng.uniform(-np.pi, np.pi, 300)
    got = J.has_leading_track(je, jeta, jphi, ev, pt, eta, phi, 0.6, 4.0)
    ref = np.array([((ev == je[i]) & (pt > 4.0)
                     & (np.hypot(eta - jeta[i], K.delta_phi(phi, jphi[i])) < 0.6)).any()
                    for i in range(len(je))])
    assert np.array_equal(got, ref) and got.any() and not got.all()


def test_partons_holes_and_flavour(tmp_path):
    # event 0: a hole and its partner copy in hadronization_input; event 1: no hole
    partons = np.array([[0, 21, 1000, 5.0, 3.0, 0.0, 4.0],      # (shower, pid, pstat, E, px, py, pz)
                        [0, 1, -1, 2.0, 0.0, 1.5, 1.0],
                        [1, 2, 0, 9.0, 0.0, 9.0, 0.0]])
    hin = np.array([[0, 501, 0, 2.2, 0.0, 1.5, 1.0],            # (pid, col, acol, E, px, py, pz)
                    [0, 0, 0, 1.0, 0.3, 0.0, 0.0]])
    init = np.array([[0, 21, 1000, 3.0, 0.0, 4.0, 5.0], [0, 2, 1000, -3.0, 0.0, -4.0, 5.0],
                     [1, 1, 1000, 0.0, 9.0, 0.0, 9.0]])     # (shower, pid, pstat, px, py, pz, E)
    with h5py.File(tmp_path / "j.h5", "w") as h:
        h["partons/data"], h["partons/offsets"] = partons, [0, 2, 3]
        h["hadronization_input/data"], h["hadronization_input/offsets"] = hin, [0, 2, 2]
        h["initiators/data"], h["initiators/offsets"] = init, [0, 2, 3]
    with h5py.File(tmp_path / "j.h5") as h:
        neg = J.negative_partons(h, 2)
        hard = J.hard_partons(h, 2)
    assert np.array_equal(neg, [[0, 2.0, 0.0, 1.5, 1.0], [0, 2.2, 0.0, 1.5, 1.0]])
    assert hard.shape == (3, 4) and list(hard[:, 0]) == [0, 0, 1] and list(hard[:, 1]) == [21, 2, 1]
    _, eta0, phi0 = K.pt_eta_phi(np.array([[5.0, 3.0, 0.0, 4.0]]))
    fl = J.jet_flavour(np.array([0, 1, 1]), np.array([eta0[0], 0.0, 3.0]),
                       np.array([phi0[0], np.pi / 2, np.pi / 2]), hard, 0.4)
    assert list(fl) == [2, 1, 0]
    with h5py.File(tmp_path / "e.h5", "w"):
        pass
    with h5py.File(tmp_path / "e.h5") as h:
        assert J.negative_partons(h, 1).shape == (0, 5) and J.hard_partons(h, 1).shape == (0, 4)
