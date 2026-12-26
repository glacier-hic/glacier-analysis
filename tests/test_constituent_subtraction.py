"""analysis/jetcorr/jetmap.py's constituent subtraction against fastjet-contrib's, and in the jet finder."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis"))
from jetcorr.jetmap import CS, Clusterer, constituent_subtract  # noqa: E402

# (p_T, eta, phi, m) and the number of particles left of jet() by fastjet-contrib's
# ConstituentSubtractor::do_subtraction (FastJet 3.5.2; deltaR, do_mass_subtraction, no zero-p_T particles)
REF = [
    (CS(), (96.97988811, 0.2019832563, -0.2744056525, 31.57247404), 21),
    (CS(0.0), (96.93647538, 0.2057820209, -0.2733547572, 31.89796773), 29),
    (CS(1, 0.1), (102.5448817, 0.2072141938, -0.255715176, 34.5382086), 32),
]


def jet():
    """60 particles, three of them hard, and 64 ghosts: (p_T, y, phi, m_T - p_T)"""
    r, n = np.random.RandomState(1), 60
    part = np.c_[-.8 * np.log(r.random_sample(n)) + .2, .3 + r.uniform(-.4, .4, n), r.uniform(-.4, .4, n) % (2 * np.pi), np.zeros(n)]
    part[:3, 0] = 40, 25, 9
    m = np.where(r.random_sample(n) < .7, .14, 0.)
    part[:, 3] = np.sqrt(part[:, 0] ** 2 + m ** 2) - part[:, 0]
    y, f = np.meshgrid(np.arange(-.05, .7, .1), np.arange(-.35, .4, .1))
    return part, np.c_[np.full(y.size, .6), y.ravel(), f.ravel() % (2 * np.pi), np.full(y.size, .01)]


@pytest.mark.parametrize("cs, want, left", REF)
def test_against_fastjet_contrib(cs, want, left):
    part, ghost = jet()
    pt, dm = constituent_subtract(part, ghost, cs)
    k = pt > 0
    assert k.sum() == left
    pt, y, phi, mt = pt[k], part[k, 1], part[k, 2], (pt + dm)[k]
    px, py, pz, e = (pt * np.cos(phi)).sum(), (pt * np.sin(phi)).sum(), (mt * np.sinh(y)).sum(), (mt * np.cosh(y)).sum()
    got = np.hypot(px, py), np.arcsinh(pz / np.hypot(px, py)), np.arctan2(py, px), np.sqrt(e * e - px * px - py * py - pz * pz)
    np.testing.assert_allclose(got, want, rtol=1e-7)


def test_without_distance_limit_the_scalar_sum_is_exact():
    part, ghost = jet()
    pt, _ = constituent_subtract(part, ghost)
    assert (pt >= 0).all() and np.isclose(pt.sum(), part[:, 0].sum() - ghost[:, 0].sum())


def test_rounded_photon_counts_as_massless():
    part, ghost = jet()
    part[0, 3] = -.05
    assert constituent_subtract(part, ghost)[1].min() >= 0


def event(fj, seed):
    """A 100 GeV jet at eta = 0.5, phi = 1 on a flat, fluctuating background of massless particles"""
    r = np.random.RandomState(seed)
    n = 3000
    pt, y, phi = r.gamma(2., .4, n), r.uniform(-2.6, 2.6, n), r.uniform(0, 2 * np.pi, n)
    pt, y, phi = np.r_[pt, 60, 30, 10], np.r_[y, .5, .5, .5], np.r_[phi, 1, 1, 1]
    return [fj.PseudoJet(*map(float, x)) for x in np.c_[pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(y), pt * np.cosh(y)]]


def test_jet_finder():
    fj = pytest.importorskip("fastjet")
    area, cons = Clusterer(fj, .4), Clusterer(fj, .4, cs=CS())
    d = []
    for seed in range(12):
        ev = event(fj, seed)
        a, c = area.jets(ev, True, 20.)[0], cons.jets(ev, True, 20.)[0]
        assert c[0] == a[0] and c[4:6] == a[4:6]                    # the same raw jet, area and rho
        assert c[7] < a[7] and np.isclose(c[8], 60, atol=2)
        assert cons.jets(ev, True, 20.) == [x for x in cons.jets(ev, True, -np.inf) if x[1] > 20.]
        assert cons.jets(ev, False, 20.) == area.jets(ev, False, 20.)
        d.append((c[1] - 100, np.hypot(a[2] - .5, a[3] - 1), np.hypot(c[2] - .5, c[3] - 1)))
    dpt, da, dc = np.array(d).T
    assert abs(dpt.mean()) < 5 and dc.mean() < .6 * da.mean()       # the background pulls the axis less


def test_both_subtractions_from_one_clustering():
    fj = pytest.importorskip("fastjet")
    area, cons = Clusterer(fj, .4), Clusterer(fj, .4, cs=CS())
    for seed in range(4):
        ev = event(fj, seed)
        assert cons.both(ev, 20.) == (area.jets(ev, True, 20.), cons.jets(ev, True, 20.))
