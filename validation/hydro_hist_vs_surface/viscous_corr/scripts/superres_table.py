#!/usr/bin/env python
"""The super-resolution ceiling test (run_superres.sh): every variant against ref (MUSIC's
own surface), from an analyze.py summary and the variants' particlize files.

    python superres_table.py summary_superres.npz --dirs SUPERRES --variants ref V0 ...

Per variant, relative to ref with paired bootstrap errors over events (background leg unless
stated): dNch/deta at |eta| < 0.5 and its eta shape (|eta| bins to 4, both sides folded),
identified dN/dy and <pT> at |y| < 0.5, v2{2}, v3{2} (charged, |eta| < 1, 0.2 < pT < 3 GeV,
and below / above pT = 0.6 GeV), the jet wake dE = E(|eta| < 1) of the jet leg minus that of
its background [GeV, absolute and relative]; then the surfaces: cells per leg and seconds per
leg (make_surfaces.py's hist_seconds, upsampling included).
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hadron_table import observables, shift  # noqa: E402

ETA_FOLD = ((0, 0.5), (0.5, 1), (1, 2), (2, 3), (3, 4))
PT_SPLIT = 0.6


def vn_bins(z, v, leg, n, lo, hi):
    """('vn', per-event v_n^2 estimates) from the Q vectors of the PTV bins in [lo, hi)."""
    h = f"had/{v}/{leg}/"
    e = z["edges/PTV_EDGES"]
    b = np.nonzero((e[:-1] >= lo - 1e-9) & (e[1:] <= hi + 1e-9))[0]
    ns = z[h + "n_samples"].astype(float)
    Q = z[h + "Q"][:, n - 1, b].sum(axis=1) * ns
    N = z[h + "NQ"][:, b].sum(axis=1) * ns
    return ("vn", (np.abs(Q) ** 2 - N) / (N * (N - 1)))


def extra_observables(z, v):
    out = {}
    c = 0.5 * (z["edges/ETA_EDGES"][1:] + z["edges/ETA_EDGES"][:-1])
    dn = z[f"had/{v}/bg/dndeta"]
    for lo, hi in ETA_FOLD:
        m = (np.abs(c) >= lo) & (np.abs(c) < hi)
        out[f"dNch/deta |eta| {lo}-{hi}"] = dn[:, m].mean(axis=1)
    for n in (2, 3):
        out[f"v{n}{{2}} pT<{PT_SPLIT}"] = vn_bins(z, v, "bg", n, 0.2, PT_SPLIT)
        out[f"v{n}{{2}} pT>{PT_SPLIT}"] = vn_bins(z, v, "bg", n, PT_SPLIT, 3.0)
    h = f"had/{v}/bg/"
    ns = z[h + "n_samples"].astype(float)
    Q4, N4 = z[h + "Q"][:, 3, -1] * ns, z[h + "NQ"][:, -1] * ns      # integrated bin
    out["v4{2}"] = ("vn", (np.abs(Q4) ** 2 - N4) / (N4 * (N4 - 1)))
    out["wake dE |eta|<1"] = z[f"had/{v}/jet/E_eta1"] - z[f"had/{v}/bg/E_eta1"]
    return out


def surface_info(d):
    """cells per leg (mean over units used) and seconds per leg, from the particlize files."""
    import h5py
    import hdf5plugin  # noqa: F401
    res = {"cells_jet": [], "cells_bg": [], "sec_jet": [], "sec_bg": [], "fno_s": [],
           "fno_gb": []}
    upsample = lattice = fno = None
    seen = set()
    for p in sorted(glob.glob(os.path.join(d, "*_particlize.h5"))):
        with h5py.File(p, "r") as f:
            st = json.loads(f.attrs.get("hvs_settings", "{}"))
            upsample = st.get("upsample", {}).get("factors", upsample)
            lattice = st.get("lattice", lattice)
            bf = st.get("bg_from", {}).get("file")
            if bf and bf not in seen and os.path.exists(bf):     # the FNO prediction's cost
                seen.add(bf)
                with h5py.File(bf, "r") as g:
                    for key, col in (("fno_s", "predict_seconds"), ("fno_gb", "gpu_peak_gb")):
                        x = g[f"events/{col}"][:]
                        res[key] += list(x[np.isfinite(x)])
                    up = [int(v) for v in g.attrs.get("fno_refine", [])]
                    fno = f"FNO{up}" if up and up != [1, 1, 1] else "FNO"
            for leg in ("jet", "bg"):
                n = np.diff(f[f"surface/{leg}/offsets"][:])
                res[f"cells_{leg}"] += list(n[n > 0])
                k = f"events/hist_seconds_{leg}"
                if k in f:
                    s = f[k][:]
                    res[f"sec_{leg}"] += list(s[np.isfinite(s)])
    if fno:
        upsample = fno + (f"+{upsample}" if upsample else "")
    return ({k: (np.mean(x) if len(x) else np.nan) for k, x in res.items()},
            upsample, lattice)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("summary")
    ap.add_argument("--dirs", required=True, help="the variants' parent directory")
    ap.add_argument("--variants", nargs="+", required=True, help="the first is the base")
    ap.add_argument("--bg-only", action="store_true", dest="bg_only",
                    help="no jet-leg rows and no wake (variants with the background leg alone)")
    a = ap.parse_args()
    z = np.load(a.summary, allow_pickle=True)
    base, vs = a.variants[0], a.variants[1:]
    nev = len(z[f"had/{base}/bg/E_eta1"])
    print(f"super-resolution ceiling: shifts relative to {base} [%] (paired bootstrap over "
          f"{nev} events), background leg unless stated")
    rows = {v: {**observables(z, v, "bg"), **extra_observables(z, v)}
            for v in a.variants}
    if a.bg_only:
        for v in a.variants:
            rows[v] = {k: x for k, x in rows[v].items()
                       if not (k.startswith("wake") or k.startswith("jet "))}
    else:
        jet = {v: observables(z, v, "jet") for v in a.variants}
        for v in a.variants:
            for k in ("v2{2}", "v3{2}", "dNch/deta"):
                rows[v][f"{k} (jet leg)"] = jet[v][k]
    names = [k for k in rows[base] if not k.startswith("dNch/deta |eta|")] + \
        [k for k in rows[base] if k.startswith("dNch/deta |eta|")]
    w = 17
    print(f"{'':26s}" + "".join(f"{v:>{w}s}" for v in vs))
    for k in names:
        line = f"{k:26s}"
        for v in vs:
            r, e = shift(rows[v][k], rows[base][k])
            line += f"{100 * r:+9.2f} ±{100 * e:5.2f} "
        print(line)
    print("\nabsolute values")
    print(f"{'':26s}" + "".join(f"{v:>{w}s}" for v in a.variants))
    from hadron_table import value
    for k in ("dNch/deta", "v2{2}", "v3{2}", "v4{2}", "v2{2} pT<0.6", "v2{2} pT>0.6") + \
            (() if a.bg_only else ("wake dE |eta|<1",)):
        print(f"{k:26s}" + "".join(f"{value(rows[v][k]):{w}.4g}" for v in a.variants))
    print("\nsurfaces (mean per leg)")
    print(f"{'':10s}{'cells jet':>12s}{'cells bg':>12s}{'s/leg jet':>11s}{'s/leg bg':>10s}"
          f"{'FNO s/ev':>10s}{'FNO GB':>8s}  refinement  lattice (dtau,dx,deta)")
    for v in a.variants:
        info, up, lat = surface_info(os.path.join(a.dirs, v))
        print(f"{v:10s}{info['cells_jet']:12.0f}{info['cells_bg']:12.0f}"
              f"{info['sec_jet']:11.1f}{info['sec_bg']:10.1f}{info['fno_s']:10.1f}"
              f"{info['fno_gb']:8.1f}  {str(up):10s}  {lat}")


if __name__ == "__main__":
    main()
