"""The jet finding as a step of its own: every sample's jets of one hadrons-only file -> a small .npz.

    python jetfile.py OUT.npz STEM [--pp] [--events FIRST LAST] [-R R] [--cs-alpha A] [--cs-dmax R] [--pre GeV]

    from jetcorr.jetfile import JetFile
    f = JetFile("OUT.npz")
    f.jets("cs", e, k)          # event e, oversample k: an array (n, 9) of jetmap.JET_NAMES, hardest first

Finding the jets of a full Pb+Pb event takes ~0.15 s, reading them back nothing: cuts, classes, a
smearing or the choice of the subtraction need no second pass.  STEM: the file's path without
``_hadrons_*.h5``.  Per oversample k of an event the full event is bulk_jet k + jet_frag k.  Three kinds of
jets, anti-k_T of radius R in |eta| < 2 (jetcorr.jetmap):

    rhoA   the full event's above 30 GeV, rho A subtracted
    cs     the same clustering's above 30 GeV, subtracted by constituent
    frag   those of the fragments alone above 10 GeV, no subtraction (``--pp``, a vacuum file: only these)

An oversample whose fragments have no jet above ``--pre`` (75 GeV) is not analysed (``done`` False, its frag
jets are there): for a trigger jet well above it.  Lower it for softer ones (0: every oversample).
"""
import argparse
import os
import sys

import h5py
import hdf5plugin  # noqa: F401
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from jetcorr.jetmap import CS, JET_NAMES, Clusterer  # noqa: E402

NEUTRINOS = (12, 14, 16)
PT_MIN = {"rhoA": 30.0, "cs": 30.0, "frag": 10.0}
EXACT = ("pt", "eta", "phi")                # stored in double precision, the rest in single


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


def pseudojets(fj, p, pid):
    return [fj.PseudoJet(q[1], q[2], q[3], q[0]) for q in p[~np.isin(pid, NEUTRINOS)].tolist()]


def find(stem, first=0, last=None, pp=False, R=0.4, cs=CS(), pre=75.0):
    """-> the jet file's arrays of the events first ... last - 1"""
    import fastjet as fj
    G = Hadrons(f"{stem}_hadrons_jet_frag.h5")
    J = None if pp else Hadrons(f"{stem}_hadrons_bulk_jet.h5")
    last = len(G) if last is None else min(last, len(G))
    C = Clusterer(fj, R, cs=cs)
    kinds = ("frag",) if pp else ("rhoA", "cs", "frag")
    jets, n, done = {t: [] for t in kinds}, {t: [] for t in kinds}, []
    for e in range(first, last):
        gp, gi, go = G.unit(e)
        if not pp:
            p, i, o = J.unit(e)
            assert len(o) == len(go)
        for k in range(len(go) - 1):
            g = slice(go[k], go[k + 1])
            found = dict(frag=C.jets(pseudojets(fj, gp[g], gi[g]), False, PT_MIN["frag"]))
            ok = pp or bool(found["frag"]) and found["frag"][0][1] > pre
            if ok and not pp:
                b = slice(o[k], o[k + 1])
                full = pseudojets(fj, np.concatenate([p[b], gp[g]]), np.concatenate([i[b], gi[g]]))
                found["rhoA"], found["cs"] = C.both(full, PT_MIN["rhoA"])
            done.append(ok)
            for t in kinds:
                jets[t] += found.get(t, [])
                n[t].append(len(found.get(t, [])))
    out = dict(first=first, last=last, stem=os.path.basename(stem), R=R, pre=0.0 if pp else pre, pp=pp,
               cs_alpha=cs.alpha, cs_max_dist=np.nan if cs.max_dist is None else cs.max_dist,
               done=np.array(done, bool).reshape(last - first, -1))
    for t in kinds:
        x = np.array(jets[t], float).reshape(-1, len(JET_NAMES))
        out[f"{t}_n"] = np.array(n[t], np.int16).reshape(last - first, -1)
        out.update({f"{t}_{m}": x[:, c].astype(float if m in EXACT else np.float32) for c, m in enumerate(JET_NAMES)})
    return out


class JetFile:
    """A jet file: ``jets(kind, e, k)``, ``done[e - first, k]``, and its settings ``info``"""

    def __init__(self, path):
        z = dict(np.load(path))
        self.done, self.first, self.last, self.stem = z["done"], int(z["first"]), int(z["last"]), str(z["stem"])
        self.info = {k: z[k].item() for k in ("R", "pre", "pp", "cs_alpha", "cs_max_dist")}
        self.kinds = [k[:-2] for k in z if k.endswith("_n")]
        self.x = {t: np.column_stack([z[f"{t}_{m}"] for m in JET_NAMES]) for t in self.kinds}
        self.off = {t: np.r_[0, np.cumsum(z[f"{t}_n"], dtype=int)] for t in self.kinds}

    def jets(self, kind, e, k):
        if not self.first <= e < self.last:
            raise IndexError(f"event {e}: the file has {self.first} to {self.last - 1}")
        i = (e - self.first) * self.done.shape[1] + k
        return self.x[kind][self.off[kind][i]:self.off[kind][i + 1]]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("stem")
    ap.add_argument("--pp", action="store_true", help="a vacuum file: jet_frag alone, no background")
    ap.add_argument("--events", type=int, nargs=2, default=(0, None), metavar=("FIRST", "LAST"))
    ap.add_argument("-R", type=float, default=0.4, help="the jets' radius (default %(default)s)")
    ap.add_argument("--cs-alpha", type=float, default=CS().alpha, metavar="A", help="the constituent subtraction's p_T exponent (default %(default)s, CMSSW's)")
    ap.add_argument("--cs-dmax", type=float, default=None, metavar="R", help="its largest particle-ghost distance (default: no limit, CMSSW's)")
    ap.add_argument("--pre", type=float, default=75.0, metavar="GeV", help="skip oversamples whose fragments have no jet above it (default %(default)s)")
    a = ap.parse_args()
    np.savez_compressed(a.out, **find(a.stem, *a.events, pp=a.pp, R=a.R, cs=CS(a.cs_alpha, a.cs_dmax), pre=a.pre))
