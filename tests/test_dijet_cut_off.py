"""The dijet analysis on a file with events that MUSIC cut off at the edge of its grid: from the hadrons to the final
step it gives what a file without these events gives."""
import os
import subprocess
import sys

import numpy as np
import pytest

fj = pytest.importorskip("fastjet")
h5py = pytest.importorskip("h5py")
pytest.importorskip("hdf5plugin")
H = pytest.importorskip("pyglacier.hadrons_h5")
if not hasattr(H, "cut_off"):
    pytest.skip("this pyglacier does not know cut-off events", allow_module_level=True)
ANA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis")
sys.path[:0] = [ANA, os.path.join(ANA, "dijet")]
import json  # noqa: E402

import dijet_map  # noqa: E402
from dijet_deta import Data  # noqa: E402
from jetcorr.jetfile import JetFile, Tracks, find  # noqa: E402

NS = 2
#: event 0: its jet leg cut off; 2: its background, which 3 uses too (without a flag of its own)
JET, BG, BG_UNIT = [1, 0, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0], [0, 0, 1, 1, 2, 2]


def hadrons(r, n, jets=()):
    pt, y, phi = r.uniform(1., 3.9, n), r.uniform(-2.6, 2.6, n), r.uniform(0, 2 * np.pi, n)
    for j in jets:
        pt, y, phi = np.r_[pt, j[0]], np.r_[y, j[1]], np.r_[phi, j[2]]
    mt = np.sqrt(pt ** 2 + .14 ** 2)
    return np.c_[mt * np.cosh(y), pt * np.cos(phi), pt * np.sin(phi), mt * np.sinh(y)].astype(np.float32)


def write(path, events, **units):
    s = [p for e in events for p in e]
    with h5py.File(path, "w") as f:
        f["hadrons/p"], f["hadrons/pid"] = np.concatenate(s), np.full(sum(map(len, s)), 211, np.int32)
        f["hadrons/unit_offsets"] = np.arange(len(events) + 1) * NS
        f["hadrons/sample_offsets"] = np.r_[0, np.cumsum([len(p) for p in s])]
        for k, v in units.items():
            f["units/" + k] = np.asarray(v)


def analyse(folder, files):
    """files: per file the events and backgrounds to write and its flags -> Data, the last file's jets, tracks and map"""
    os.makedirs(folder)
    maps, tracks = [], []
    for name, (ev, bgs, bulk, frag, bg, jet_cut, bg_cut) in files.items():
        s = f"{folder}/{name}"
        u = dict(bg_unit=[bgs.index(BG_UNIT[e]) for e in ev], n_coll=[1000 + 100 * BG_UNIT[e] for e in ev], pthat_bin=[e % 4 for e in ev],
                 pthat=np.full(len(ev), 150.), jet_hit_boundary=[jet_cut[e] for e in ev], bg_hit_boundary=[bg_cut[e] for e in ev])
        write(s + "_hadrons_bulk_jet.h5", [bulk[e] for e in ev], **u)
        write(s + "_hadrons_jet_frag.h5", [frag[e] for e in ev], **u)
        write(s + "_hadrons_bulk_bg.h5", [bg[b] for b in bgs])
        json.dump({"pthat_bin_sigma_gen_mb": [4., 3., 2., 1.]}, open(s + ".json", "w"))
        np.savez(s + "_jets.npz", **find(s, tracks=s + "_tracks.npz"))
        dijet_map.main(s + "_map.npz", s, s + "_jets.npz", s + "_tracks.npz")
        maps.append(s + "_map.npz")
        tracks.append(s + "_tracks.npz")
    subprocess.run([sys.executable, os.path.join(ANA, "dijet", "bulk_lab.py"), f"{folder}/bulk.npz", *tracks, "-j", "2"], check=True, stdout=subprocess.DEVNULL)
    return Data(maps, mix=2, bulk=f"{folder}/bulk.npz"), JetFile(s + "_jets.npz"), Tracks(s + "_tracks.npz"), dict(np.load(s + "_map.npz"))


def test_cut_off_events_are_left_out(tmp_path):
    r = np.random.RandomState(8)
    n, none = len(JET), [0] * len(JET)
    files, whole = {}, {}
    for name, jet_cut, bg_cut in (("a", none, none), ("b", JET, BG)):
        bulk = [[hadrons(r, 1500) for _ in range(NS)] for _ in range(n)]
        frag = [[hadrons(r, 20, ((250., .6 - .2 * e, 1.), (200., -.7, 1. + np.pi))) for _ in range(NS)] for e in range(n)]
        bg = [[hadrons(r, 1500) for _ in range(NS)] for _ in range(3)]
        keep = [e for e in range(n) if name == "a" or e in (1, 4, 5)]
        files[name] = list(range(n)), [0, 1, 2], bulk, frag, bg, jet_cut, bg_cut
        whole[name] = keep, sorted({BG_UNIT[e] for e in keep}), bulk, frag, bg, none, none
    with pytest.warns(RuntimeWarning, match="events 0, 2, 3 left out"):
        s, j, t, m = analyse(tmp_path / "flagged", files)
    w, *_, mw = analyse(tmp_path / "whole", whole)
    assert j.done.any(1).tolist() == [False, True, False, False, True, True] and not len(j.jets("rhoA", 0, 0))
    assert sorted(t.row["jet_frag"]) == [1, 4, 5] and sorted(t.row["bulk_bg"]) == [0, 2]
    assert m["events"].tolist() == [1, 4, 5] and m["ev"].tolist() == [1, 4, 5] and m["cut_off"] == 3 and m["bin_n"].tolist() == mw["bin_n"].tolist()
    assert (s.N, s.nb, s.cut_off) == (w.N, w.nb, 3) == (9, 5, 3) and w.cut_off == 0
    for a, b in ((s.w, w.w), (s.bg, w.bg), (s.d, w.d), (s.n_coll, w.n_coll), *((s.ME[k], w.ME[k]) for k in w.ME), *((s.C[k], w.C[k]) for k in w.C if k != "O")):
        assert np.array_equal(a, b)                        # O: which oversample it takes depends on the event's number
    assert s.d.sum() == 9 * NS and s.C["Z"].sum() > 0
