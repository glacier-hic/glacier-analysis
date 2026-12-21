#!/usr/bin/env python
"""Hadron-level shifts between hist_vs_surface variants from an analyze.py summary:
event by event, relative to a base variant, background leg, mid-rapidity.

    python hadron_table.py summary.npz --base ref --variants ref_ideal hist ...
"""
import argparse

import numpy as np


def observables(z, v, leg="bg"):
    h = f"had/{v}/{leg}/"
    eta_e = z["edges/ETA_EDGES"]
    c = 0.5 * (eta_e[1:] + eta_e[:-1])
    mid = np.abs(c) < 0.5
    dnch = z[h + "dndeta"][:, mid].mean(axis=1)
    dndy = z[h + "dndy"]
    sumpt = z[h + "sumpt"]
    ns = z[h + "n_samples"].astype(float)
    Q = z[h + "Q"]
    NQ = z[h + "NQ"]
    out = {"dNch/deta": dnch}
    for name, cols in (("pi", (0, 1)), ("K", (2, 3)), ("p", (4, 5))):
        out[f"dN/dy {name}"] = dndy[:, cols].sum(axis=1)
        out[f"<pT> {name}"] = (sumpt[:, cols].sum(axis=1), dndy[:, cols].sum(axis=1))
    # integrated flow bin = last column; harmonics n = 1..NMAX along axis 1
    for n in (2, 3):
        Qs = Q[:, n - 1, -1] * ns
        Ns = NQ[:, -1] * ns if NQ.ndim == 2 else NQ[:, n - 1, -1] * ns
        out[f"v{n}{{2}}"] = ("vn", (np.abs(Qs) ** 2 - Ns) / (Ns * (Ns - 1)))
    return out


def value(o):
    if isinstance(o, tuple) and isinstance(o[0], str):
        return np.sqrt(np.mean(o[1]))
    if isinstance(o, tuple):
        return np.sum(o[0]) / np.sum(o[1])
    return np.mean(o)


def shift(o, b, n_boot=400, seed=3):
    """relative shift value(o)/value(b) - 1 with a paired bootstrap over events."""
    rng = np.random.default_rng(seed)
    N = len(b[1] if isinstance(b, tuple) else b)

    def take(x, i):
        if isinstance(x, tuple):
            return (x[0], x[1][i]) if isinstance(x[0], str) else (x[0][i], x[1][i])
        return x[i]
    r0 = value(o) / value(b) - 1
    bs = []
    for _ in range(n_boot):
        i = rng.integers(0, N, N)
        bs.append(value(take(o, i)) / value(take(b, i)) - 1)
    return r0, np.nanstd(bs)   # v_n^2 < 0 in a bootstrap sample (small v3): sqrt -> nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("summary")
    ap.add_argument("--base", default="ref")
    ap.add_argument("--variants", nargs="+", required=True)
    ap.add_argument("--leg", default="bg")
    a = ap.parse_args()
    z = np.load(a.summary, allow_pickle=True)
    base = observables(z, a.base, a.leg)
    obs = {v: observables(z, v, a.leg) for v in a.variants}
    names = list(base)
    print(f"leg {a.leg}, shifts relative to {a.base} [%], paired bootstrap errors")
    print(f"{'':12s}" + "".join(f"{v:>22s}" for v in a.variants))
    for k in names:
        row = f"{k:12s}"
        for v in a.variants:
            r, e = shift(obs[v][k], base[k])
            row += f"{100 * r:+13.2f} ± {100 * e:5.2f}"
        print(row)


if __name__ == "__main__":
    main()
