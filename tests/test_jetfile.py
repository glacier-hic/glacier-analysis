"""analysis/jetcorr/jetfile.py: the jets of a small hadron file, written, read back and found directly."""
import os
import sys

import numpy as np
import pytest

fj = pytest.importorskip("fastjet")
h5py = pytest.importorskip("h5py")
pytest.importorskip("hdf5plugin")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis"))
from jetcorr.jetfile import Hadrons, JetFile, Tracks, charged, find, pseudojets, rapidity  # noqa: E402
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


def write(path, samples, **attrs):
    with h5py.File(path, "w") as f:
        f.attrs.update(attrs)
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
        if f.done[e, k]:                                                            # the rapidities: FastJet's
            for kind, seq in (("frag", fj.ClusterSequence(pseudojets(fj, frag[i][0].astype(float), frag[i][1]), C.akt)),
                              ("rhoA", fj.ClusterSequenceArea(full, C.akt, C.area))):
                raw = seq.inclusive_jets(5.)
                j = f.jets(kind, e, k)
                same = [min(raw, key=lambda q: abs(q.pt() - x)) for x in j[:, 0]]       # p_T,raw is kept in single precision
                np.testing.assert_allclose([q.pt() for q in same], j[:, 0], rtol=1e-6)
                np.testing.assert_allclose(rapidity(j, kind), [q.rap() for q in same], atol=1e-5)
                assert (np.abs(rapidity(j, kind)) <= np.abs(j[:, 2]) + 1e-12).all()
        assert np.array_equal(pp.jets("frag", e, k), f.jets("frag", e, k)) and len(vac) == 2
        if e == 1:
            assert np.array_equal(part.jets("cs", e, k), f.jets("cs", e, k))
    with pytest.raises(IndexError):
        part.jets("cs", 0, 0)


def test_decays_and_tracks(tmp_path):
    """A base-level file is read with the same decays as GLACIER's readers, and the track file holds its charged hadrons"""
    H = pytest.importorskip("pyglacier.hadrons_h5")
    r = np.random.RandomState(5)
    legs = {}
    for leg, n in (("bulk_jet", 400), ("bulk_bg", 400), ("jet_frag", 60)):
        s = [hadrons(r, n, 0. if "bulk" in leg else 120.) for _ in range(NEV * NS)]
        for _, pid in s:
            pid[:n] = r.choice([211, 111, 221, 311, 3212, 2212], n)
        for p, pid in s:                                    # on their mass shells
            m = np.select([pid == 211, pid == 111, pid == 221, pid == 311, pid == 3212, pid == 2212], [.13957, .13498, .54785, .49761, 1.19264, .93827], 0.)
            p[:, 0] = np.sqrt((p[:, 1:].astype(float) ** 2).sum(1) + m ** 2)
        path = f"{tmp_path / 'b'}_hadrons_{leg}.h5"
        write(path, s, decay_level="base", tag=leg)
        with h5py.File(path, "a") as f:
            f["hadrons/pstat"] = np.zeros(len(f["hadrons/pid"]), np.int32)
            f["units/seed"], f["units/bg_unit"] = np.arange(NEV) + 11, np.array([0, 0, 2])
        legs[leg] = path
    stem = str(tmp_path / "b")
    np.savez(tmp_path / "j.npz", **find(stem, pre=0., tracks=str(tmp_path / "t.npz")))
    np.savez(tmp_path / "s.npz", **find(stem, pre=0., decay_to=None, tracks=str(tmp_path / "ts.npz")))
    j, t, s = JetFile(tmp_path / "j.npz"), Tracks(tmp_path / "t.npz"), Tracks(tmp_path / "ts.npz")
    assert j.info["level"] == t.level == "standard" and s.level == "stored" and t.stem == j.stem == "b"
    assert sorted(t.row["bulk_bg"]) == [0, 2]
    for leg, path in legs.items():
        with h5py.File(path) as f:
            want, stored = H.read_units(f, NEV), f["hadrons/pid"][:]
        assert np.isin([111, 221, 311, 3212], stored).all() and not np.isin([111, 221, 311, 3212], np.abs(want["pid"])).any()
        for u in t.row[leg]:
            p, pid, o = Hadrons(path).unit(u)
            k = np.arange(want["unit_offsets"][u], want["unit_offsets"][u + 1] + 1)
            w = slice(want["sample_offsets"][k[0]], want["sample_offsets"][k[-1]])
            assert np.array_equal(p, want["p"][w]) and np.array_equal(pid, np.abs(want["pid"][w]))
            assert np.array_equal(o, want["sample_offsets"][k] - want["sample_offsets"][k[0]])
            for got, a, b in zip(t.unit(leg, u), o[:-1], o[1:]):
                c = charged(p[a:b], pid[a:b])
                assert np.array_equal(got[0] >= 2, c[0] >= 2)
                for x, y in zip(got, c):
                    np.testing.assert_allclose(x, y, atol=6e-5)
    assert sum(len(x[0]) for u in range(NEV) for x in t.unit("bulk_jet", u)) > sum(len(x[0]) for u in range(NEV) for x in s.unit("bulk_jet", u))
