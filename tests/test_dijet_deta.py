"""analysis/dijet/dijet_deta.py: the mixed events against the integral of the lab density seen from every axis, tracks
without a signal around axes that end at |eta| = 1, and a signal-free sample through the whole chain."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis", "dijet"))
from dijet_deta import Data, da, mixed_events  # noqa: E402


def test_mixed_events():
    rng = np.random.default_rng(1)
    n, n_events, groups = 400, 30, 3
    ev, cls, flip = rng.integers(0, n_events, n), rng.integers(0, 4, n), rng.random(n) < .5
    y = rng.uniform(-1, 1, n)
    y[:40], y[40:80] = np.round(y[:40], 1), np.round(y[40:80], 1) + .05        # whole and half bins
    ev[100:140], cls[100:140], y[100:140] = 7, 2, .33    # equal shifts in one event, reflected and not
    dens, group = rng.random((groups, 2, len(da.ETAC))), rng.integers(0, groups, n_events)
    want = np.zeros((n_events, 4, 2, da.N_DY))
    below = np.concatenate([np.zeros((groups, 2, 1)), dens.cumsum(-1)], -1)     # the integral up to every lab edge
    for i in range(n):
        m = np.array([np.diff(np.interp(da.DY + y[i], da.ETA, below[group[ev[i]], p])) for p in (0, 1)])
        want[ev[i], cls[i]] += m[:, ::-1] if flip[i] else m
    np.testing.assert_allclose(mixed_events(ev, cls, y, flip, dens, group, n_events), want, atol=1e-12)


def test_no_false_slope():
    """Tracks independent of the axis over their mixed events: flat, also with axes that pile up below |eta| = 1"""
    rng = np.random.default_rng(4)
    n = 2000000
    y, tracks, one = 1 - .5 * rng.random(n) ** 3, rng.uniform(-2.4, 2.4, n), np.zeros(n, int)
    X = np.histogram(tracks - y, da.DY)[0]
    exact = mixed_events(one, one, y, one > 0, da.flat_density(2)[None] / 48, one[:1], 1)[0, 0, 0]
    whole, m = np.unique(np.round(y * 10), return_counts=True)       # the axis rounded to 0.1
    rounded = sum(c * da.mixed_event([w / 10], da.flat_density(1))[0, 0] for w, c in zip(whole, m)) / 48
    k = exact > 300
    limit = k.sum() + 4 * np.sqrt(2 * k.sum())
    chi2 = [((X[k] - M[k]) ** 2 / np.maximum(M[k], 1)).sum() for M in (exact, rounded)]
    assert chi2[0] < limit < chi2[1]


def test_flat_sample_gives_zero(tmp_path):
    """Contents equal to the flat density's own mixed events: R_asym - R_sym = 0 in every bin"""
    rng = np.random.default_rng(2)
    files, nev, k = [], 40, 5
    for f in range(3):
        ev, cls = np.repeat(np.arange(nev), k), rng.integers(0, 4, nev * k)
        y, flip = rng.uniform(-1, 1, nev * k), rng.random(nev * k) < .5
        X = mixed_events(ev, cls, y, flip, da.flat_density(2)[None], np.zeros(nev, int), nev)
        D = np.zeros((nev, 2, 4))
        np.add.at(D, (ev, 0, cls), 1)
        rows = np.zeros((nev * k, 9))
        rows[:, 0], rows[:, 2], rows[:, 3], rows[:, 4] = ev, cls, y, flip
        files.append(str(tmp_path / f"{f}.npz"))
        np.savez(files[-1], rows=rows, ev=np.arange(nev), D=D, F=X, O=X, G=X, B=0 * X, lab=np.ones((nev, 2, len(da.ETAC))),
                 first=0, last=nev, stem=str(f), bg_unit=np.arange(nev) // 10, n_coll=np.ones(nev), pthat_bin=np.arange(nev) % 4,
                 bin_sigma=np.ones(4), bin_n=np.full(4, nev // 4))
    s = Data(files, mix=1)
    assert (s.N, s.nb) == (3 * nev, 12)
    for name in ("F", "T"):
        v, e = s.obs(name)
        assert np.nanmax(np.abs(v)) < 1e-10 and np.nanmax(np.abs(e)) < 1e-10
