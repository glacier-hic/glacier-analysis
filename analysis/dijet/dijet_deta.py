"""The final step of CMS HIN-25-012's dijet analysis (arXiv:2602.19431) from dijet_map.py's maps,
with jetcorr.deta_asym (classes, mixed events, sideband, R_asym - R_sym, jackknife over hydro
backgrounds).

    from dijet_deta import Data
    s = Data(files, bulk="bulk_lab.npz")     # p+p: Data(files, mix=1)
    v, e = s.obs("F")                        # values and errors; s.cov: their covariance

    python dijet_deta.py MAP.npz... [--bulk bulk_lab.npz] [--mix 10]      # the integrals, printed

An event's weight is its pThat window's cross section per event x N_coll.  The contents, and the
density their mixed events are made of (always within ``mix`` classes of N_coll):

    F, O   the full event, one oversample of it        other dijet events (CMS's procedure)
    Fb     the full event                              the bulk alone
    N      bulk_bg + the fragments (no wake)           the bulk alone
    B, Bd  bulk_bg                                     the bulk alone; other dijet events
    Z      the bulk's own density (closure)            other dijet events
    T      wake + fragments (F - B)                    flat: the geometric acceptance
    W      the wake (F - B - G)                        flat
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from jetcorr import deta_asym as da  # noqa: E402

GAP = ["0.0-0.5", "0.5-1.0", "1.0-1.5", "1.5-2.0"]
PT = {"1-2": 0, "2-4": 1}
#: the near-side yield per unit Delta eta -> the two readings of CMS's tables, which name no unit
CONV = {"per 0.2 bin": 0.2, "per unit, per radian": 1 / np.pi}
#: the density of each content's mixed events
MIXING = dict(F="dijet", O="dijet", Bd="dijet", Z="dijet", Fb="bulk", N="bulk", B="bulk", T="flat", W="flat")
NORM = da.full_acceptance(1.0)              # jet1's |eta| < 1


def mixed_events(ev, cls, y, flip, dens, group, n_events):
    """The mixed event of every selected oversample (event ev, gap class cls, axis y, reflected where
    flip), summed per event and class -> (n_events, 4, 2, N_DY).  dens: (n_groups, 2, N_ETA), group:
    every event's.  Seen from an axis, a lab bin lies across two Delta eta bins and is shared between
    them, as the tracks are.  (deta_asym.mixed_event moves it into one, which rounds the axis to 0.1:
    with axes that end at |eta| = 1 that leaves a false slope in the bulk.)  Equal whole shifts of an
    event are added once."""
    nE = len(da.ETAC)
    out = np.zeros((n_events, 4, 2, da.N_DY))
    u = (da.ETA[0] - y - da.DY[0]) / da.WIDTH                # where the first lab bin starts
    j = np.floor(u + 1e-9).astype(int)
    f = np.clip(u - j, 0, 1)                                 # the share in the next Delta eta bin
    key, inv = np.unique(np.column_stack([ev, cls, j, flip]).astype(int), axis=0, return_inverse=True)
    share = [np.bincount(inv.ravel(), x, len(key))[:, None, None] for x in (1 - f, f)]
    for j0 in np.unique(key[:, 2]):
        for r in (0, 1):                                     # apart: += adds an event and class once
            k = (key[:, 2] == j0) & (key[:, 3] == r)
            h = np.zeros((k.sum(), 2, da.N_DY + 1))
            for i in (0, 1):
                h[..., j0 + i:j0 + i + nE] += dens[group[key[k, 0]]] * share[i][k]
            h = h[..., :-1]
            out[key[k, 0], key[k, 1]] += h[..., ::-1] if r else h
    return out


class Data:
    """The maps ``files`` of one sample; ``mix``: the number of N_coll classes of the mixed events;
    ``bulk``: bulk_lab.py's file (needed for Fb, N, B and Z)."""

    def __init__(self, files, mix=10, bulk=None):
        M = [dict(np.load(f)) for f in sorted(files)]
        n = np.sum([m["bin_n"] for m in M], 0)
        self.sigma = np.sum([m["bin_sigma"] * m["bin_n"] for m in M], 0) / n
        if bulk:
            z = np.load(bulk)
            of_stem = {str(a): i for i, a in enumerate(z["stem"])}
        w, bg, D, R, X, W, n_coll = [], [], [], [], {k: [] for k in "FOGB"}, [], []
        dens = {"dijet": [], "bulk": []}                 # per background: weighted densities
        norm = {"dijet": [], "bulk": []}                 # ... and their weights
        nb = off = 0
        for m in M:
            u, first_of, inv = np.unique(m["bg_unit"], return_index=True, return_inverse=True)
            wt = (self.sigma / n)[m["pthat_bin"].astype(int)] * m["n_coll"]
            e = np.searchsorted(m["events"], m["ev"]) if "events" in m else m["ev"] - int(m["first"])    # those with a dijet
            w.append(wt[e])
            bg.append(nb + inv[e])
            D.append(m["D"])
            W.append(wt)
            n_coll.append(m["n_coll"][first_of])
            for k in X:
                X[k].append(m[k])
            q = wt[e] * m["D"][:, 0].sum(1)              # weighted number of dijets
            h = np.zeros((len(u), 2, len(da.ETAC)))
            np.add.at(h, inv[e], q[:, None, None] * m["lab"][e])
            dens["dijet"].append(h)
            norm["dijet"].append(np.bincount(inv[e], q, len(u)))
            if bulk:
                b = np.bincount(inv, wt, len(u))
                lab = z["lab"][of_stem[str(m["stem"])]]
                lab = lab[np.isfinite(lab[:, 0, 0])]
                assert len(lab) == len(u), (str(m["stem"]), "other backgrounds than in the bulk's file")
                dens["bulk"].append(b[:, None, None] * lab)
                norm["bulk"].append(b)
            r = m["rows"][m["rows"][:, 2] >= 0]
            R.append(np.column_stack([off + np.searchsorted(m["ev"], r[:, 0]), r[:, 2:5]]))
            nb += len(u)
            off += len(e)
        self.w, self.bg, self.nb, self.N = np.concatenate(w), np.concatenate(bg), nb, sum(map(len, W))
        self.cut_off = sum(int(m.get("cut_off", 0)) for m in M)     # events left out: MUSIC stopped at its grid's edge
        D = np.concatenate(D).astype(float)
        self.d, self.d1 = D[:, 0], D[:, 1]               # dijets per class: all oversamples, one
        self.n_coll = np.concatenate(n_coll)
        group = da.quantile_classes(self.n_coll, mix)
        R = np.concatenate(R)
        rows = R[:, 0].astype(int), R[:, 1].astype(int), R[:, 2], R[:, 3] > 0
        self.ME = {"flat": mixed_events(*rows, da.flat_density(2)[None], np.zeros(off, int), off)}
        for k in ("dijet", "bulk") if bulk else ("dijet",):
            a, b = np.concatenate(dens[k]), np.concatenate(norm[k])
            rho = np.array([a[group == c].sum(0) / b[group == c].sum() for c in range(mix)])
            self.ME[k] = mixed_events(*rows, rho, group[self.bg], off)
        F, O, G, B = (np.concatenate(X[k]).astype(float) for k in "FOGB")
        self.C = {"F": F, "Fb": F, "O": O, "N": B + G, "B": B, "Bd": B, "T": F - B, "W": F - B - G}
        if bulk:
            self.C["Z"] = self.ME["bulk"] / 2            # the near side is half of phi
        self.block = da.blocks_of(self.bg, 100)

    def neff(self, c, oversamples=40):
        """The effective number of dijets of gap class c"""
        q = self.w * self.d[:, c]
        return q.sum() ** 2 / (self.w * q).sum() / oversamples

    def obs(self, name):
        """R_asym - R_sym per unit Delta eta -> values, errors (3 gap classes, 2 pT, 24): CMS's 23
        bins of 0.2, and last the integral over its 10 signal bins.  Sets ``cov``."""
        d = self.d1 if name == "O" else self.d
        sums = []                                        # contents, mixed events, dijets per block
        for x in (self.C[name], self.ME[MIXING[name]], d):
            x = x * self.w.reshape(-1, *[1] * (x.ndim - 1))
            sums.append(np.array([x[self.block == b].sum(0) for b in np.unique(self.block)]))

        def value(num, me, den):
            y, acc = da.corrected(num[:, :, None], den, me, NORM, with_acceptance=True)
            v = da.rebin(da.asym_minus_sym(y, acceptance=acc)[0])[0]
            return np.concatenate([v, np.nansum(v[..., :10], -1, keepdims=True) * .2], -1)

        total, g = [x.sum(0) for x in sums], len(sums[0])
        reps = np.array([value(*[t - x[j] for t, x in zip(total, sums)]) for j in range(g)])
        dev = reps - np.nanmean(reps, 0)
        self.cov = (g - 1) / g * np.einsum("j...a,j...b->...ab", dev, dev)
        return value(*total), np.sqrt((g - 1) / g * np.nansum(dev ** 2, 0))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("maps", nargs="+")
    ap.add_argument("--bulk", help="bulk_lab.py's file")
    ap.add_argument("--mix", type=int, default=10, help="N_coll classes of the mixed events (p+p: 1)")
    a = ap.parse_args()
    s = Data(a.maps, a.mix, a.bulk)
    print(f"{s.N} events, {s.nb} backgrounds, {s.cut_off} events cut off by MUSIC left out; effective dijets: "
          + ", ".join(f"{g}: {s.neff(c):.0f}" for c, g in enumerate(GAP)))
    print("the integral over CMS's signal bins, per unit Delta eta:")
    for name in s.C:
        if MIXING[name] in s.ME:
            v, e = s.obs(name)
            print(f"  {name:2s} " + "  ".join(f"{p} GeV {GAP[c + 1]}: {v[c, k, -1]:+.3f} +- {e[c, k, -1]:.3f}"
                                              for p, k in PT.items() for c in range(3)))
