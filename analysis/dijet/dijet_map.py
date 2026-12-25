"""The map step of CMS HIN-25-012's dijet analysis (arXiv:2602.19431) for one hadrons-only file.

    python dijet_map.py OUT.npz STEM [--pp] [--events FIRST LAST]

STEM: the file's path without ``_hadrons_*.h5``.  Per oversample k of an event the full event is
bulk_jet k + jet_frag k (``--pp``: a vacuum file, jet_frag alone).  Jets: anti-kT R = 0.4, rho A
subtracted (jetcorr.jetmap; not for p+p); jet1 and jet2 are the two hardest in |eta| < 2, with
jet1 > 130 GeV and |eta| < 1, jet2 > 50 GeV, dphi > 5 pi / 6; gap class and reflection per
oversample (jetcorr.deta_asym).

Contents per event and class, summed over the event's oversamples: charged tracks in |eta| < 2.4
on jet1's near side, 1-2 and 2-4 GeV, on deta_asym's Delta eta grid:

    F  the full event            O  one oversample of it
    G  the jet's fragments       B  the event's bulk_bg twin (wake + fragments = F - B)

and every event's lab eta density of the full event (``lab``), for the mixed events.  Oversamples
whose fragments alone have no jet above PRE are skipped.
"""
import argparse
import json
import os
import sys

import fastjet as fj
import h5py
import hdf5plugin  # noqa: F401
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from jetcorr import deta_asym as da  # noqa: E402
from jetcorr.jetmap import Clusterer  # noqa: E402

PRE = 75.0                                  # GeV; loses 0.7 % of the dijets
NAMES = ("F", "O", "G", "B")
PT_BINS = [-.5, .5, 1.5]                    # the index of 1-2 and 2-4 GeV
NEUTRAL = np.array([22, 111, 130, 310, 311, 221, 331, 333, 223, 113, 2112, 3122, 3212, 3322, 12, 14, 16])
NEUTRINOS = (12, 14, 16)


class Hadrons:
    """One hadron file: a unit's hadrons and the edges of its oversamples"""

    def __init__(self, path):
        self.f = h5py.File(path)
        h = self.f["hadrons"]
        self.p, self.pid = h["p"], h["pid"]
        self.uo, self.so = h["unit_offsets"][:], h["sample_offsets"][:]

    def __len__(self):
        return len(self.uo) - 1

    def unit(self, u):
        """-> p (n, 4: E, px, py, pz), |pid|, the oversamples' edges"""
        a, b = self.uo[u], self.uo[u + 1]
        o = self.so[a:b + 1]
        return self.p[o[0]:o[-1]].astype(float), np.abs(self.pid[o[0]:o[-1]]), o - o[0]


def pseudojets(p, pid):
    return [fj.PseudoJet(q[1], q[2], q[3], q[0]) for q in p[~np.isin(pid, NEUTRINOS)].tolist()]


def tracks(p, pid):
    """Charged hadrons with 1 < pT < 4 GeV in |eta| < 2.4 -> pT bin (0, 1), eta, phi"""
    pt = np.hypot(p[:, 1], p[:, 2])
    m = (pt > 1) & (pt < 4) & ~np.isin(pid, NEUTRAL)
    p, pt = p[m], pt[m]
    eta = np.arcsinh(p[:, 3] / pt)
    k = np.abs(eta) < da.TRACK_ETA
    return (pt[k] >= 2).astype(int), eta[k], np.arctan2(p[k, 2], p[k, 1])


def near(t, eta1, phi1):
    """The tracks on jet1's near side (|Delta phi| < pi/2) in Delta eta -> (2, N_DY)"""
    ip, eta, phi = t
    n = np.abs((phi - phi1 + np.pi) % (2 * np.pi) - np.pi) < np.pi / 2
    return np.histogram2d(ip[n], eta[n] - eta1, bins=[PT_BINS, da.DY])[0]


def lab(t):
    """The tracks in lab eta, all phi -> (2, N_ETA)"""
    return np.histogram2d(t[0], t[1], bins=[PT_BINS, da.ETA])[0]


def dijet(js):
    """jet1, jet2 of a list of (_, pT, eta, phi), or None if they miss CMS's cuts"""
    js = sorted(js, key=lambda x: -x[1])
    if len(js) < 2:
        return None
    j1, j2 = js[:2]
    dphi = abs((j1[3] - j2[3] + np.pi) % (2 * np.pi) - np.pi)
    ok = j1[1] > 130 and abs(j1[2]) < 1 and j2[1] > 50 and dphi > 5 * np.pi / 6
    return (j1, j2) if ok else None


def main(out, stem, first=0, last=None, pp=False):
    G = Hadrons(f"{stem}_hadrons_jet_frag.h5")
    J, B = (None, None) if pp else (Hadrons(f"{stem}_hadrons_{t}.h5") for t in ("bulk_jet", "bulk_bg"))
    nev = len(G)
    last = nev if last is None else min(last, nev)
    U = {k: G.f["units"][k][:] for k in ("pthat_bin", "pthat")}
    if pp:                                  # every event its own block of the jackknife
        U.update(bg_unit=np.arange(nev), n_coll=np.ones(nev))
    else:
        U.update({k: J.f["units"][k][:] for k in ("bg_unit", "n_coll")})
        assert np.array_equal(U["bg_unit"], G.f["units"]["bg_unit"][:])
    btr = {}
    for u in () if pp else {int(x) for x in U["bg_unit"][first:last]}:
        p, i, o = B.unit(u)
        btr[u] = [tracks(p[a:b], i[a:b]) for a, b in zip(o[:-1], o[1:])]
    C = Clusterer(fj, 0.4)
    rows, ev, cont, D = [], [], [], []
    L = np.zeros((last - first, 2, len(da.ETAC)))
    for e in range(first, last):
        gp, gi, go = G.unit(e)
        ns = len(go) - 1
        L[e - first] = lab(tracks(gp, gi)) / ns
        if not pp:
            p, i, o = J.unit(e)
            assert len(o) - 1 == ns
            L[e - first] = (lab(tracks(p, i)) + L[e - first] * ns) / ns
        X, d, one = np.zeros((4, 4, 2, da.N_DY)), np.zeros((2, 4)), (7 * e + 3) % ns
        for k in range(ns):
            g = slice(go[k], go[k + 1])
            if pp:
                jj = dijet(C.jets(pseudojets(gp[g], gi[g]), False, 30.0))
                ref = jj[0][1] if jj else 0.0
            else:
                js = C.jets(pseudojets(gp[g], gi[g]), False, 5.0)
                if not js or js[0][1] <= PRE:
                    continue
                ref, b = js[0][1], slice(o[k], o[k + 1])
                jj = dijet(C.jets(pseudojets(np.concatenate([p[b], gp[g]]), np.concatenate([i[b], gi[g]])), True, 30.0))
            if jj is None:
                continue
            j1, j2 = jj
            c, r = da.gap_class(np.array([j1[2]]), np.array([j2[2]]))
            c, r = int(c[0]), bool(r[0])
            rows.append((e, k, c, j1[2], r, j1[1], j2[2], j2[1], ref))
            if c < 0:
                continue
            full = frag = near(tracks(gp[g], gi[g]), j1[2], j1[3])
            bg = np.zeros_like(frag)
            if not pp:
                full = near(tracks(p[b], i[b]), j1[2], j1[3]) + frag
                bg = near(btr[int(U["bg_unit"][e])][k], j1[2], j1[3])
            for n, h in enumerate((full, full * (k == one), frag, bg)):
                X[n, c] += h[:, ::-1] if r else h
            d[0, c] += 1
            d[1, c] += k == one
        if d.sum():
            ev.append(e)
            cont.append(X)
            D.append(d)
    js, N = json.load(open(stem + ".json")), len(ev)
    np.savez_compressed(
        out, rows=np.array(rows, float).reshape(-1, 9), ev=np.array(ev, int), D=np.array(D).reshape(N, 2, 4),
        lab=L.astype(np.float32), first=first, last=last, stem=os.path.basename(stem),
        **{n: np.array([x[m] for x in cont], np.float32).reshape(N, 4, 2, da.N_DY) for m, n in enumerate(NAMES)},
        **{k: v[first:last] for k, v in U.items()}, bin_sigma=js["pthat_bin_sigma_gen_mb"],
        bin_n=np.bincount(U["pthat_bin"][first:last].astype(int), minlength=4))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("stem")
    ap.add_argument("--pp", action="store_true", help="a vacuum file: jet_frag alone, no background")
    ap.add_argument("--events", type=int, nargs=2, default=(0, None), metavar=("FIRST", "LAST"))
    a = ap.parse_args()
    main(a.out, a.stem, *a.events, pp=a.pp)
