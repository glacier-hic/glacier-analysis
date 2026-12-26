"""The jet finding as a step of its own: every sample's jets of one hadrons-only file -> a small .npz.

    python jetfile.py OUT.npz STEM [--tracks TRACKS.npz] [--pp] [--decay-to LEVEL] [--events FIRST LAST] [-R R]
                      [--cs-alpha A] [--cs-dmax R] [--pre GeV]

    from jetcorr.jetfile import JetFile, Tracks
    f = JetFile("OUT.npz")
    f.jets("cs", e, k)          # event e, oversample k: an array (n, 9) of jetmap.JET_NAMES, hardest first
    t = Tracks("TRACKS.npz")
    t.unit("jet_frag", e)       # event e: every oversample's (pt, eta, phi)

Finding the jets of a full Pb+Pb event takes ~0.15 s, reading them back nothing: cuts, classes, a
smearing or the choice of the subtraction need no second pass.  STEM: the file's path without
``_hadrons_*.h5``.  Per oversample k of an event the full event is bulk_jet k + jet_frag k.  Three kinds of
jets, anti-k_T of radius R in |eta| < 2 (jetcorr.jetmap):

    rhoA   the full event's above 30 GeV, rho A subtracted
    cs     the same clustering's above 30 GeV, subtracted by constituent
    frag   those of the fragments alone above 10 GeV, no subtraction (``--pp``, a vacuum file: only these)

The hadrons are read at a decay level, as by GLACIER's readers and with their decays: productions store
pi0, eta, Sigma0 and K0 undecayed, and ``--decay-to auto`` (the default) decays them.  ``--tracks`` keeps
the decayed charged hadrons too (1 < p_T < 4 GeV, |eta| < 2.4, of jet_frag, bulk_jet and bulk_bg; steps
of 1/16384 GeV and 1e-4), so that no later step has to read and decay the hadrons again.

An oversample whose fragments have no jet above ``--pre`` (75 GeV) is not analysed (``done`` False, its frag
jets are there): for a trigger jet well above it.  Lower it for softer ones (0: every oversample).

Events that MUSIC cut off at the edge of its grid (pyglacier.hadrons_h5.cut_off) are left out with a warning, as by
GLACIER's readers: no jets, no tracks, ``done`` False and ``cut_off`` True.
"""
import argparse
import os
import sys
import warnings

import h5py
import hdf5plugin  # noqa: F401
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from common import decay as D  # noqa: E402
import pyglacier.hadrons_h5 as H  # noqa: E402
from jetcorr.jetmap import CS, JET_NAMES, Clusterer  # noqa: E402

NEUTRINOS = (12, 14, 16)
NEUTRAL = np.array([22, 111, 130, 310, 311, 221, 331, 333, 223, 113, 2112, 3122, 3212, 3322, 12, 14, 16])
TRACK_PT, TRACK_ETA = (1.0, 4.0), 2.4
STEP = {"pt": 2.0 ** -14, "eta": 1e-4, "phi": 1e-4}     # 2 GeV and eta's bin edges fall on a step
PT_MIN = {"rhoA": 30.0, "cs": 30.0, "frag": 10.0}
EXACT = ("pt", "eta", "phi")                # stored in double precision, the rest in single


class Hadrons:
    """One hadron file: a unit's hadrons at a decay level and the edges of its oversamples"""

    def __init__(self, path, decay_to="auto"):
        self.f = h5py.File(path)
        h = self.f["hadrons"]
        self.p, self.pid = h["p"], h["pid"]
        self.uo, self.so = h["unit_offsets"][:], h["sample_offsets"][:]
        self.level = D.decay_level(self.f, decay_to)            # None: as stored
        self.tag = str(self.f.attrs.get("tag", ""))
        self.units = {k: v[:] for k, v in self.f["units"].items()} if "units" in self.f else {}

    def __len__(self):
        return len(self.uo) - 1

    def unit(self, u):
        """-> p (n, 4: E, px, py, pz), |pid|, the oversamples' edges"""
        a, b = self.uo[u], self.uo[u + 1]
        o = self.so[a:b + 1]
        p, pid = self.p[o[0]:o[-1]], self.pid[o[0]:o[-1]]
        o = o - o[0]
        if self.level is not None:
            n = len(pid)
            r = H.decay_samples({"pid": pid, "pstat": np.zeros(n, np.int32), "p": p, "x": np.zeros((n, 0), np.float32)},
                                o, [0, b - a], {k: v[u:u + 1] for k, v in self.units.items()} or {"unit": [u]},
                                self.tag, self.level)
            p, pid, o = r["p"], r["pid"], r["sample_offsets"]
        return p.astype(float), np.abs(pid), o


def cut_off(units, n):
    """Which of a hadron file's ``n`` events MUSIC cut off at the edge of its grid, from their table ``units``"""
    c = H.cut_off(units)
    return np.zeros(n, bool) if c is None else c


def rapidity(jets, kind):
    """The rapidity of a jet file's jets (n, 9) of one ``kind``, from their own four-momenta (rhoA: the jet before the
    subtraction, whose axis and mass it keeps).  A jet's |eta| is larger than its |y|, the more so the larger its mass
    (with rhoA mostly the bulk's)"""
    jets = np.asarray(jets, float).reshape(-1, len(JET_NAMES))
    pt, eta, m = (jets[:, JET_NAMES.index(c)] for c in ("pt_raw" if kind == "rhoA" else "pt", "eta", "m"))
    return np.arcsinh(np.sinh(eta) / np.sqrt(1 + (np.maximum(m, 0) / pt) ** 2))


def charged(p, pid):
    """Charged hadrons with 1 < p_T < 4 GeV in |eta| < 2.4 -> p_T, eta, phi"""
    pt = np.hypot(p[:, 1], p[:, 2])
    m = (pt > TRACK_PT[0]) & (pt < TRACK_PT[1]) & ~np.isin(pid, NEUTRAL)
    p, pt = p[m], pt[m]
    eta = np.arcsinh(p[:, 3] / pt)
    k = np.abs(eta) < TRACK_ETA
    return pt[k], eta[k], np.arctan2(p[k, 2], p[k, 1])


class TrackWriter:
    """The charged tracks of a file's legs, collected unit by unit"""

    def __init__(self):
        self.x, self.n, self.units = {}, {}, {}

    def add(self, leg, u, p, pid, o):
        t = [charged(p[a:b], pid[a:b]) for a, b in zip(o[:-1], o[1:])]
        self.units.setdefault(leg, []).append(u)
        self.n.setdefault(leg, []).append([len(x[0]) for x in t])
        self.x.setdefault(leg, []).append(
            [np.floor(np.concatenate(v) / STEP[c]).astype(np.uint16 if c == "pt" else np.int16) for c, v in zip(STEP, zip(*t))])

    def save(self, path, **info):
        out = {f"{g}_n": np.array(n, np.int32) for g, n in self.n.items()}
        out.update({f"{g}_unit": np.array(u) for g, u in self.units.items()})
        out.update({f"{g}_{c}": np.concatenate([x[i] for x in v]) for g, v in self.x.items() for i, c in enumerate(STEP)})
        np.savez_compressed(path + ".tmp.npz", **out, **info)
        os.replace(path + ".tmp.npz", path)


class Tracks:
    """A track file: ``unit(leg, u)`` -> the (p_T, eta, phi) of every oversample of the leg's unit u (jet_frag and
    bulk_jet: the event, bulk_bg: the background)"""

    def __init__(self, path):
        with np.load(path) as z:
            self.x = {k: z[k] for k in z.files}
        self.stem, self.level = str(self.x["stem"]), str(self.x["level"])
        self.row = {k[:-5]: {int(u): i for i, u in enumerate(v)} for k, v in self.x.items() if k.endswith("_unit")}
        self.off = {g: np.r_[0, np.cumsum(self.x[f"{g}_n"], dtype=int)] for g in self.row}

    def unit(self, leg, u):
        n = self.x[f"{leg}_n"].shape[1]
        o = self.off[leg][self.row[leg][int(u)] * n:][:n + 1]
        c = [(self.x[f"{leg}_{c}"][o[0]:o[-1]] + 0.5) * s for c, s in STEP.items()]
        return [tuple(v[a:b] for v in c) for a, b in zip(o[:-1] - o[0], o[1:] - o[0])]


def pseudojets(fj, p, pid):
    return [fj.PseudoJet(q[1], q[2], q[3], q[0]) for q in p[~np.isin(pid, NEUTRINOS)].tolist()]


def find(stem, first=0, last=None, pp=False, R=0.4, cs=CS(), pre=75.0, decay_to="auto", tracks=None):
    """-> the jet file's arrays of the events first ... last - 1; ``tracks``: the track file to write"""
    import fastjet as fj
    G = Hadrons(f"{stem}_hadrons_jet_frag.h5", decay_to)
    J = None if pp else Hadrons(f"{stem}_hadrons_bulk_jet.h5", decay_to)
    T = TrackWriter()
    last = len(G) if last is None else min(last, len(G))
    cut = cut_off(G.units, len(G)) | (False if pp else cut_off(J.units, len(G)))
    if cut[first:last].any():
        assert not cut[first:last].all(), (stem, "every event was cut off")
        warnings.warn(f"{stem}: events {', '.join(map(str, first + np.flatnonzero(cut[first:last])))} left out: MUSIC cut "
                      "them off at the edge of its grid", RuntimeWarning, stacklevel=2)
    C = Clusterer(fj, R, cs=cs)
    kinds = ("frag",) if pp else ("rhoA", "cs", "frag")
    jets, n, done = {t: [] for t in kinds}, {t: [] for t in kinds}, []
    for e in range(first, last):
        if cut[e]:
            ns = int(G.uo[e + 1] - G.uo[e])
            done += [False] * ns
            for t in kinds:
                n[t] += [0] * ns
            continue
        gp, gi, go = G.unit(e)
        if not pp:
            p, i, o = J.unit(e)
            assert len(o) == len(go)
        if tracks:
            T.add("jet_frag", e, gp, gi, go)
            if not pp:
                T.add("bulk_jet", e, p, i, o)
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
    level = "stored" if G.level is None else str(G.level)
    if tracks:
        if not pp:
            B = Hadrons(f"{stem}_hadrons_bulk_bg.h5", decay_to)
            for u in np.unique(J.units["bg_unit"][first:last][~cut[first:last]]):
                T.add("bulk_bg", int(u), *B.unit(int(u)))
        T.save(tracks, stem=os.path.basename(stem), level=level)
    out = dict(first=first, last=last, stem=os.path.basename(stem), level=level, R=R, pre=0.0 if pp else pre, pp=pp,
               cs_alpha=cs.alpha, cs_max_dist=np.nan if cs.max_dist is None else cs.max_dist,
               cut_off=cut[first:last], done=np.array(done, bool).reshape(last - first, -1))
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
        self.info["level"] = str(z.get("level", "stored"))      # files without it: read undecayed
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
    ap.add_argument("--tracks", metavar="TRACKS.npz", help="write the charged tracks of 1-4 GeV here as well")
    D.add_decay_to_option(ap)
    ap.add_argument("--pp", action="store_true", help="a vacuum file: jet_frag alone, no background")
    ap.add_argument("--events", type=int, nargs=2, default=(0, None), metavar=("FIRST", "LAST"))
    ap.add_argument("-R", type=float, default=0.4, help="the jets' radius (default %(default)s)")
    ap.add_argument("--cs-alpha", type=float, default=CS().alpha, metavar="A", help="the constituent subtraction's p_T exponent (default %(default)s, CMSSW's)")
    ap.add_argument("--cs-dmax", type=float, default=None, metavar="R", help="its largest particle-ghost distance (default: no limit, CMSSW's)")
    ap.add_argument("--pre", type=float, default=75.0, metavar="GeV", help="skip oversamples whose fragments have no jet above it (default %(default)s)")
    a = ap.parse_args()
    np.savez_compressed(a.out, **find(a.stem, *a.events, pp=a.pp, R=a.R, cs=CS(a.cs_alpha, a.cs_dmax), pre=a.pre,
                                      decay_to=a.decay_to, tracks=a.tracks))
