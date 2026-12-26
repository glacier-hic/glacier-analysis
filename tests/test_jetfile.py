"""analysis/jetcorr/jetfile.py: the jets of a small hadron file, written, read back and found directly."""
import os
import sys

import numpy as np
import pytest

fj = pytest.importorskip("fastjet")
h5py = pytest.importorskip("h5py")
pytest.importorskip("hdf5plugin")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis"))
from jetcorr.jetfile import JetFile, find, pseudojets  # noqa: E402
from jetcorr.jetmap import CS, Clusterer  # noqa: E402

NEV, NS = 3, 2


def hadrons(r, n, jet=0.0):
    """n soft pions (and a back-to-back jet pair of ``jet`` GeV), a neutrino last -> p (E, px, py, pz), pid"""
    pt, y, phi = r.gamma(2., .4, n), r.uniform(-2.6, 2.6, n), r.uniform(0, 2 * np.pi, n)
    if jet:
        pt, y, phi = np.r_[pt, jet, jet - 5], np.r_[y, .5, -.7], np.r_[phi, 1, 1 + np.pi]
    mt = np.sqrt(pt ** 2 + .14 ** 2)
    p = np.c_[mt * np.cosh(y), pt * np.cos(phi), pt * np.sin(phi), mt * np.sinh(y)]
    return np.r_[p, [[500., 500., 0., 0.]]].astype(np.float32), np.r_[np.full(len(p), 211), 12].astype(np.int32)


def write(path, samples):
    with h5py.File(path, "w") as f:
        f["hadrons/p"], f["hadrons/pid"] = (np.concatenate(x) for x in zip(*samples))
        f["hadrons/unit_offsets"] = np.arange(NEV + 1) * NS
        f["hadrons/sample_offsets"] = np.r_[0, np.cumsum([len(p) for p, _ in samples])]


def test_jet_file(tmp_path):
    r = np.random.RandomState(3)
    bulk = [hadrons(r, 2500) for _ in range(NEV * NS)]
    frag = [hadrons(r, 10, 60. if i == 1 else 120.) for i in range(NEV * NS)]        # event 0, oversample 1: below pre
    stem = str(tmp_path / "a")
    write(stem + "_hadrons_bulk_jet.h5", bulk)
    write(stem + "_hadrons_jet_frag.h5", frag)
    np.savez(tmp_path / "j.npz", **find(stem))
    np.savez(tmp_path / "part.npz", **find(stem, 1, 2))
    np.savez(tmp_path / "pp.npz", **find(stem, pp=True))
    f, part, pp = (JetFile(tmp_path / x) for x in ("j.npz", "part.npz", "pp.npz"))
    assert f.done.tolist() == [[True, False], [True, True], [True, True]] and pp.done.all() and pp.kinds == ["frag"]
    assert f.info["R"] == .4 and f.info["pre"] == 75. and f.info["cs_alpha"] == CS().alpha and np.isnan(f.info["cs_max_dist"])
    C = Clusterer(fj, .4, cs=CS())
    for i in range(NEV * NS):
        e, k = divmod(i, NS)
        vac = C.jets(pseudojets(fj, frag[i][0].astype(float), frag[i][1]), False, 10.)
        full = pseudojets(fj, *(np.concatenate(x) for x in zip((bulk[i][0].astype(float), bulk[i][1]), (frag[i][0].astype(float), frag[i][1]))))
        area, cons = C.both(full, 30.) if f.done[e, k] else ([], [])
        for kind, want in (("frag", vac), ("rhoA", area), ("cs", cons)):
            got = f.jets(kind, e, k)
            assert len(got) == len(want)
            for a, b in zip(got, want):
                assert tuple(a[1:4]) == b[1:4]                                      # p_T, eta, phi: exact
                np.testing.assert_allclose(a, b, rtol=1e-6)
        assert np.array_equal(pp.jets("frag", e, k), f.jets("frag", e, k)) and len(vac) == 2
        if e == 1:
            assert np.array_equal(part.jets("cs", e, k), f.jets("cs", e, k))
    with pytest.raises(IndexError):
        part.jets("cs", 0, 0)
