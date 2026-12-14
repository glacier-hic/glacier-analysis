#!/usr/bin/env python3
"""pTHat window layouts for CMS HIN-25-012's dijets (2602.19431) from a vacuum sample (pthat_vacuum.py), as
../zjet/test/window_layout.py does for the Z; method, assumptions and results: README_pthat.md.

    python window_layout_dijet.py                               # the scenarios of README_pthat.md, kept >= 99 %
    python window_layout_dijet.py --complete 0.975              # allow 2.5 % of the selected sigma to be missed
    python window_layout_dijet.py --scenario 0.11,10,,110 --scenario 0.2,10,,110
    python window_layout_dijet.py --eval 60-100,100-115,115-130,130-150,150-600 --scenario 0.11,10,,110

Every event carries its pTHat, so a window [a, b) has the cross section sigma = sum of its events' weights
(window sigma / events generated) and its own passing fraction f per gap class.  For N events in K windows:
  equal events per window (--jets-per-bin):  N_eff = kish (sum s f)^2 / (K sum s^2 f) x N
  optimal per window (pthat_alloc.py's idea, equal cost per event, n_k ~ s_k sqrt f_k):
                                             N_eff = kish (sum s f)^2 / (sum s sqrt f)^2 x N
N is the largest of TARGET_c / N_eff_c(N = 1) over the classes c (the binding class is printed).

Pb+Pb stand-ins on the vacuum jets: each jet's pT x (1 - delta), delta ~ Gamma(shape 2, mean dbar) cut at 0.9
(the quenching), plus a Gaussian of sigma_bg GeV (the background's fluctuations after rho A); re-sorted, then
CMS's cuts: the two hardest jets in |eta| < 2, jet1 > 130 GeV with |eta| < 1, jet2 > 50 GeV, dphi > 5pi/6.

Generator-level pre-filters, applied before shower and hydro (rejected events cost nothing; sigma x kept
fraction): the two hardest status-62 partons and |y| < ymax (run_prod_jet.py --parton-ymax Y --parton-y-mode
MODE: 'both' both partons (the default here), 'leading' the hardest, 'any' either of the two), and the hardest
one pT > ptmin (run_prod_jet.py --parton-ptmin, GLACIER 1.2.0 with X-SCAPE's <partonPtMin>).

No bias: the windows (lower edge, upper edge) and the filters together keep >= --complete of every class's
selected sigma; without this the lower edge moves to 130 GeV and drops a third of the selected dijets."""
import argparse
import glob
import itertools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))                        # jetcorr
from jetcorr import runs  # noqa: E402

GAPS = {"<0.5": (0, .5), "0.5-1.0": (.5, 1.), "1.0-1.5": (1., 1.5), "1.5-2.0": (1.5, 2.)}
#: effective dijets per class for CMS's stat error per 0.2 bin at 1-2 GeV, 0-30 %: (2.6 / err)^2, with 2.6 the
#: Z proxy's noise per effective Z (F, 40 oversamples, c00 + c01) in CMS's per-bin convention; README_pthat.md
TARGET = {"0.5-1.0": 2080, "1.0-1.5": 1880, "1.5-2.0": 1460}
EDGES = np.array([60, 80, 90, 100, 105, 110, 115, 120, 125, 130, 140, 150, 160, 180, 200, 230, 260, 300, 400, 600.])
SCENARIOS = ["0.11,10", "0,0", "0.2,10", "0.11,10,,100", "0.11,10,,110", "0.11,10,,115", "0.11,10,,120",
             "0,0,,110", "0.2,10,,110", "0.11,10,2.5,110"]


class Sample:
    def __init__(self, path):
        files = sorted(glob.glob(os.path.join(path, "w_*.npz")))
        if not files:
            sys.exit(f"no w_*.npz in {path}: run pthat_vacuum.py first")
        D = [np.load(f) for f in files]
        # Pythia's pTHat sits a hair below a window's edge for a few heavy-quark events: clamp to the window
        self.pth = np.concatenate([np.clip(d["pthat"], float(d["lo"]), float(d["hi"]) - 1e-6) for d in D])
        self.dens = np.concatenate([np.full(len(d["pthat"]), float(d["sigma"]) / len(d["pthat"])) for d in D])
        self.jets = np.concatenate([d["jets"] for d in D])
        self.p62 = np.concatenate([d["p62"] for d in D])
        self.windows = [(float(d["lo"]), float(d["hi"]), len(d["pthat"])) for d in D]
        self.fsr = str(D[0]["fsr"]) if "fsr" in D[0] else "?"
        low = self.pth < EDGES[0]
        if low.any():                                             # below the edge grid: dropped, said so
            print(f"dropped {low.sum()} events with pTHat < {EDGES[0]:g} GeV (below the edge grid)")
            for k in ("pth", "dens", "jets", "p62"):
                setattr(self, k, getattr(self, k)[~low])

    def select(self, dbar, sbg, seed=1):
        rng = np.random.default_rng(seed)
        j = self.jets
        pt = j[:, :, 0]
        if dbar > 0:
            pt = pt * (1 - np.clip(rng.gamma(2.0, dbar / 2.0, pt.shape), 0, 0.9))
        if sbg > 0:
            pt = pt + rng.normal(0, sbg, pt.shape)
        pt = np.where((j[:, :, 0] > 0) & (np.abs(j[:, :, 1]) < 2.0), pt, -1)
        o = np.argsort(-pt, axis=1)
        P, E, F = (np.take_along_axis(x, o, 1) for x in (pt, j[:, :, 1], j[:, :, 2]))
        dphi = np.abs((F[:, 0] - F[:, 1] + np.pi) % (2 * np.pi) - np.pi)
        base = (P[:, 0] > 130) & (np.abs(E[:, 0]) < 1.0) & (P[:, 1] > 50) & (dphi > 5 * np.pi / 6)
        deta = np.abs(E[:, 0] - E[:, 1])
        return {g: base & (deta >= a) & (deta < b) for g, (a, b) in GAPS.items()}


class Layout:
    """the per-interval sums of one scenario on the EDGES grid"""

    def __init__(self, S, dbar, sbg, ymax, ptmin, kish, ymode="both"):
        self.kish = kish
        cls = S.select(dbar, sbg)
        keep = np.ones(len(S.pth), bool)
        if ymax:
            ay = np.abs(S.p62[:, :, 1])
            keep &= {"both": ay.max(1), "leading": ay[:, 0], "any": ay.min(1)}[ymode] < ymax
        if ptmin:
            keep &= S.p62[:, 0, 0] > ptmin
        self.keep_frac = (S.dens * keep).sum() / S.dens.sum()
        idx = np.digitize(S.pth, EDGES) - 1
        nI = len(EDGES) - 1
        self.tot = {g: (S.dens * c).sum() for g, c in cls.items()}
        tot = sum(self.tot.values())
        self.share = {g: v / tot for g, v in self.tot.items()}
        sF = {g: np.bincount(idx, S.dens * (c & keep), nI) for g, c in cls.items()}
        self.filt_loss = max(0.0, max(1 - sF[g].sum() / self.tot[g] for g in GAPS))
        self.cW = np.concatenate([[0], np.cumsum(np.bincount(idx, S.dens * keep, nI))])
        self.cF = {g: np.concatenate([[0], np.cumsum(v)]) for g, v in sF.items()}
        self.nI = nI

    def per(self, ei, g):
        ei = np.asarray(ei)
        return self.cW[ei[1:]] - self.cW[ei[:-1]], self.cF[g][ei[1:]] - self.cF[g][ei[:-1]]

    def kept(self, ei):
        return min((self.cF[g][ei[-1]] - self.cF[g][ei[0]]) / self.tot[g] for g in GAPS)

    def need(self, ei, opt):
        worst, gw = 0.0, None
        for g, T in TARGET.items():
            s, sf = self.per(ei, g)
            if (s <= 0).any() or (sf <= 0).any():
                return np.inf, g
            f = sf / s
            den = (s * np.sqrt(f)).sum() ** 2 if opt else (s ** 2 * f).sum() * len(s)
            n = T / (self.kish * sf.sum() ** 2 / den)
            if n > worst:
                worst, gw = n, g
        return worst, gw

    def nk(self, ei, n, opt):
        s, sf = self.per(ei, "1.0-1.5")
        if not opt:
            return np.full(len(s), n / len(s))
        w = s * np.sqrt(sf / s)
        return n * w / w.sum()

    def line(self, ei, opt, label):
        n, g = self.need(ei, opt)
        s, sf = self.per(ei, "1.0-1.5")
        return (f"  {label:16s} {'-'.join(f'{EDGES[i]:g}' for i in ei):34s} N = {n:7.0f} (binding {g}; kept "
                f"{100 * self.kept(ei):.1f}%)  f_k[1.0-1.5] " + " ".join(f"{x:.3f}" for x in sf / s)
                + "  n_k " + " ".join(f"{x:.0f}" for x in self.nk(ei, n, opt)))


def parse_scenario(s):
    v = (s.split(",") + ["", "", "", "", ""])[:5]
    ymode = v[4] or "both"
    if ymode not in ("both", "leading", "any"):
        raise SystemExit(f"--scenario: the y mode is both, leading or any, got '{ymode}'")
    return (float(v[0] or 0), float(v[1] or 0), float(v[2]) if v[2] else None, float(v[3]) if v[3] else None,
            ymode)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("--vacuum", default=runs.data("dijet_pthat", "vacuum_nofsr"),
                    help="pthat_vacuum.py's directory (default runs/dijet_pthat/data/vacuum_nofsr)")
    ap.add_argument("--scenario", action="append",
                    help="dbar,sigma_bg[,ymax[,ptmin[,ymode]]], e.g. 0.11,10,,110 or 0.11,10,1.2,115,any; ymode "
                         "both (default), leading or any (repeatable; default: README_pthat.md's)")
    ap.add_argument("--complete", type=float, default=0.99,
                    help="windows x filters keep at least this fraction of every class's selected sigma (0.99)")
    ap.add_argument("--kish", type=float, default=0.848,
                    help="N_eff / N of the N_coll weights (0.848: 0-30 %%, ../zjet/test/window_layout.py)")
    ap.add_argument("--windows", default="3,4,5,6", help="numbers of windows to scan (default 3,4,5,6)")
    ap.add_argument("--eval", action="append", default=[],
                    help="also evaluate this layout, e.g. 60-100,100-115,115-130,130-150,150-600 (edges on the grid)")
    a = ap.parse_args()
    S = Sample(a.vacuum)
    grid = EDGES.tolist()
    print(f"{len(S.pth)} vacuum events (FSR {S.fsr}) in {len(S.windows)} windows "
          f"{min(w[0] for w in S.windows):g}-{max(w[1] for w in S.windows):g} GeV; edge grid {' '.join(f'{e:g}' for e in EDGES)}; "
          f"kept >= {100 * a.complete:g} %; targets " + ", ".join(f"{g} {T}" for g, T in TARGET.items()))
    for sc in a.scenario or SCENARIOS:
        dbar, sbg, ymax, ptmin, ymode = parse_scenario(sc)
        L = Layout(S, dbar, sbg, ymax, ptmin, a.kish, ymode)
        print(f"\n=== dbar {dbar:g}, sigma_bg {sbg:g} GeV, |y_parton| < {ymax}"
              + (f" ({ymode})" if ymax else "") + f", pT_parton > {ptmin}: class shares "
              + ", ".join(f"{g} {100 * v:.0f}%" for g, v in L.share.items())
              + f"; the filter keeps {100 * L.keep_frac:.2f}% of the generated sigma and loses "
              f"{100 * L.filt_loss:.1f}% of the selected (worst class)")
        for ev in a.eval:
            ei = [grid.index(float(x)) for x in [w.split("-")[0] for w in ev.split(",")] + [ev.split("-")[-1]]]
            for opt in (False, True):
                print(L.line(ei, opt, f"given, {'optimal' if opt else 'equal'}"))
        best = {}
        for K in (int(k) for k in a.windows.split(",")):
            for lo in range(L.nI):
                for hi in (L.nI - 1, L.nI):
                    if L.kept([lo, hi]) < a.complete:
                        continue
                    for inner in itertools.combinations(range(lo + 1, hi), K - 1):
                        ei = [lo, *inner, hi]
                        for opt in (False, True):
                            n, _ = L.need(ei, opt)
                            if n < best.get((K, opt), (np.inf,))[0]:
                                best[(K, opt)] = (n, ei)
        if not best:
            print(f"  no layout keeps {100 * a.complete:g} % (the filter alone loses {100 * L.filt_loss:.1f} %)")
        for (K, opt), (n, ei) in sorted(best.items()):
            print(L.line(ei, opt, f"{K} windows, {'optimal' if opt else 'equal'}"))


if __name__ == "__main__":
    main()
