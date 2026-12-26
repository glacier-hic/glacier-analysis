"""The map step of CMS HIN-25-012's dijet analysis (arXiv:2602.19431) for one hadrons-only file.

    python ../jetcorr/jetfile.py JETS.npz STEM --tracks TRACKS.npz [--pp]     # its jets and tracks: slow, once
    python dijet_map.py OUT.npz STEM JETS.npz TRACKS.npz [--subtraction rhoA|cs] [--jer pp|PbPb|C S N] [--axis eta|y]   # the dijets

STEM: the file's path without ``_hadrons_*.h5``.  Per oversample k of an event the full event is
bulk_jet k + jet_frag k (p+p: jet_frag alone).  Jets (jetcorr.jetfile): anti-kT R = 0.4, rho A
subtracted, or by constituent (p+p: neither); jet1 and jet2 are the two hardest in |eta| < 2,
with jet1 > 130 GeV and |eta| < 1, jet2 > 50 GeV, dphi > 5 pi / 6; gap class and reflection per
oversample (jetcorr.deta_asym).  ``--jer``: every jet's p_T smeared with a detector's resolution first
(jetcorr.jetres).  ``--axis y``: Delta eta is taken from jet1's rapidity instead of its pseudorapidity (CMS's), which the
jet's mass moves outwards; cuts, gap classes and reflection stay in pseudorapidity.  Jets and tracks are at the decay level of the first step (default: decayed).

Contents per event and class, summed over the event's oversamples: charged tracks in |eta| < 2.4
on jet1's near side, 1-2 and 2-4 GeV, on deta_asym's Delta eta grid:

    F  the full event            O  one oversample of it
    G  the jet's fragments       B  the event's bulk_bg twin (wake + fragments = F - B)

and every event's lab eta density of the full event (``lab``), for the mixed events.  Events that
MUSIC cut off at the edge of its grid are left out; ``events``: the numbers of the others, in the order of the per-event arrays.  Oversamples
whose fragments alone have no jet above 75 GeV (jetfile.py's --pre) are skipped: 0.7 % of the dijets.
"""
import argparse
import json
import os
import sys

import h5py
import hdf5plugin  # noqa: F401
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from jetcorr import deta_asym as da  # noqa: E402
from jetcorr.jetfile import JetFile, Tracks, cut_off, rapidity  # noqa: E402
from jetcorr.jetres import CMS, JER, smear  # noqa: E402
from jetcorr.keys import event_key  # noqa: E402

NAMES = ("F", "O", "G", "B")
PT_BINS = [-.5, .5, 1.5]                    # the index of 1-2 and 2-4 GeV


def binned(samples):
    """A unit's tracks (jetcorr.jetfile.Tracks) with the pT bin (0, 1) for pT"""
    return [((pt >= 2).astype(int), eta, phi) for pt, eta, phi in samples]


def near(t, eta1, phi1):
    """The tracks on jet1's near side (|Delta phi| < pi/2) in Delta eta -> (2, N_DY)"""
    ip, eta, phi = t
    n = np.abs((phi - phi1 + np.pi) % (2 * np.pi) - np.pi) < np.pi / 2
    return np.histogram2d(ip[n], eta[n] - eta1, bins=[PT_BINS, da.DY])[0]


def lab(t):
    """The tracks in lab eta, all phi -> (2, N_ETA)"""
    return np.histogram2d(t[0], t[1], bins=[PT_BINS, da.ETA])[0]


def dijet(js):
    """jet1, jet2 of a list of (_, pT, eta, phi, ...), or None if they miss CMS's cuts"""
    js = sorted(js, key=lambda x: -x[1])
    if len(js) < 2:
        return None
    j1, j2 = js[:2]
    dphi = abs((j1[3] - j2[3] + np.pi) % (2 * np.pi) - np.pi)
    ok = j1[1] > 130 and abs(j1[2]) < 1 and j2[1] > 50 and dphi > 5 * np.pi / 6
    return (j1, j2) if ok else None


def main(out, stem, jetfile, trackfile, subtraction="rhoA", jer=None, seed=1, axis="eta"):
    jf, T = JetFile(jetfile), Tracks(trackfile)
    assert (T.stem, T.level) == (jf.stem, jf.info["level"]), (jetfile, trackfile, "not of the same pass")
    assert jf.stem == os.path.basename(stem) and jf.info["R"] == 0.4, (jetfile, jf.stem, jf.info)
    first, last, pp = jf.first, jf.last, jf.info["pp"]
    with h5py.File(f"{stem}_hadrons_jet_frag.h5") as f:
        U = {k: f["units"][k][:] for k in ("pthat_bin", "pthat") + (() if pp else ("bg_unit",))}
        nev = len(U["pthat"])
        cut = cut_off({k: v[:] for k, v in f["units"].items()}, nev)
    if pp:                                  # every event its own block of the jackknife
        U.update(bg_unit=np.arange(nev), n_coll=np.ones(nev))
    else:
        with h5py.File(f"{stem}_hadrons_bulk_jet.h5") as f:
            assert np.array_equal(U["bg_unit"], f["units"]["bg_unit"][:])
            U["n_coll"] = f["units"]["n_coll"][:]
            cut |= cut_off({k: v[:] for k, v in f["units"].items()}, nev)
    events = first + np.flatnonzero(~cut[first:last])
    btr = {} if pp else {int(u): binned(T.unit("bulk_bg", u)) for u in np.unique(U["bg_unit"][events])}
    rows, eta1, ev, cont, D = [], [], [], [], []
    kind = "frag" if pp else subtraction
    L = np.zeros((len(events), 2, len(da.ETAC)))
    for i, e in enumerate(map(int, events)):
        g = binned(T.unit("jet_frag", e))
        j = [] if pp else binned(T.unit("bulk_jet", e))
        ns = len(g)
        assert pp or len(j) == ns
        L[i] = sum(map(lab, g + j)) / ns
        key = event_key(seed, jf.stem, e)
        X, d, one = np.zeros((4, 4, 2, da.N_DY)), np.zeros((2, 4)), (7 * e + 3) % ns
        for k in range(ns):
            js = jf.jets(kind, e, k)
            js = np.column_stack([js, rapidity(js, kind)])
            jj = dijet(js if jer is None else smear(js, jer, key, k))
            if jj is None:
                continue
            ref = jf.jets("frag", e, k)[0][1]
            j1, j2 = jj
            c, r = da.gap_class(np.array([j1[2]]), np.array([j2[2]]))
            c, r = int(c[0]), bool(r[0])
            y1 = j1[2] if axis == "eta" else j1[-1]         # the axis of Delta eta, also the mixed events'
            rows.append((e, k, c, y1, r, j1[1], j2[2], j2[1], ref))
            eta1.append(j1[2])
            if c < 0:
                continue
            full = frag = near(g[k], y1, j1[3])
            bg = np.zeros_like(frag)
            if not pp:
                full = near(j[k], y1, j1[3]) + frag
                bg = near(btr[int(U["bg_unit"][e])][k], y1, j1[3])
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
        out, rows=np.array(rows, float).reshape(-1, 9), eta1=np.array(eta1, float), axis=axis, ev=np.array(ev, int), D=np.array(D).reshape(N, 2, 4),
        lab=L.astype(np.float32), first=first, last=last, events=events, cut_off=int(cut[first:last].sum()), stem=os.path.basename(stem),
        subtraction="none" if pp else subtraction, level=T.level, jer=np.full(3, np.nan) if jer is None else np.array(jer),
        **{n: np.array([x[m] for x in cont], np.float32).reshape(N, 4, 2, da.N_DY) for m, n in enumerate(NAMES)},
        **{k: v[events] for k, v in U.items()}, bin_sigma=js["pthat_bin_sigma_gen_mb"],
        bin_n=np.bincount(U["pthat_bin"][events].astype(int), minlength=4))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("stem")
    ap.add_argument("jets", help="its jet file (../jetcorr/jetfile.py), which also says whether it is p+p")
    ap.add_argument("tracks", help="its track file (jetfile.py --tracks)")
    ap.add_argument("--subtraction", choices=("rhoA", "cs"), default="rhoA", help="Pb+Pb: rho A (default) or by constituent")
    ap.add_argument("--jer", nargs="+", metavar="X", help="smear the jets' p_T: pp or PbPb (CMS's C and S), or C S [N]")
    ap.add_argument("--jer-seed", type=int, default=1, help="another seed, another smearing (default %(default)s)")
    ap.add_argument("--axis", choices=("eta", "y"), default="eta", help="jet1's axis for Delta eta: pseudorapidity (default, CMS's) or rapidity")
    a = ap.parse_args()
    jer = a.jer and (CMS[a.jer[0]] if a.jer[0] in CMS else JER(*map(float, a.jer)))
    main(a.out, a.stem, a.jets, a.tracks, a.subtraction, jer, a.jer_seed, a.axis)
