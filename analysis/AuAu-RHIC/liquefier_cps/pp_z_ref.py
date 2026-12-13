#!/usr/bin/env python3
"""pp_z_ref.py -- the p+p (PP19) leading-fragment yields in the liquefier / close-pair-shift test's windows.

The same observables as liq_cps_compare.py (charged hadrons |eta| < 1 from the jet_frag file, z = pT / pTHat,
yields above z = 0.3 and 0.5 per fragmentation, the leading charged hadron's z), on the stored PP19 p+p sample
re-hadronized with Colorless and 10 fragmentations (shift on and shift off). The Au+Au arms keep only events
with either of the two hardest partons at |y| < 1 (run_prod_jet --parton-ymax 1 --parton-y-mode any); PP19 was
made without that cut, so it is applied here (units/parton_y_lead, parton_y_sub).

The PP19 pTHat windows (5-7, 7-9, 9-11, 11-14, 14-18, 18-23, 23-30, 30-40, ...) do not all match the Au+Au
windows: an Au+Au window is rebuilt from the PP19 events with pTHat inside it, each weighted by its PP19
window's sigma_gen / N_gen (all files of the window), so the pTHat distribution inside it is the cross
section's. Errors: weighted-mean errors over events (each event's 10 fragmentations averaged first).

Also at parton level, as the "vacuum-like fragmentation" yardstick: per event, the positive partons (pstat >= 0)
handed to Colorless with |eta| < 1 and pT > z pTHat, in p+p and in the Au+Au arms A′ (= B's partons) and C
(= D's partons, after the liquefier), read from the same files (LIQ_PROD, as run_windows.sh).

    python pp_z_ref.py                   # -> results/liq_cps_pp_ref.json
Model results, not vetted.
"""
from __future__ import annotations

import datetime as dt
import glob
import json
import os
import sys
from pathlib import Path

import h5py
import numpy as np

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from liq_cps_compare import Z_THRESHOLDS, ZLEAD_EDGES, hadron_block  # noqa: E402
from pyglacier.hadrons_h5 import HadronFileReader  # noqa: E402

LIQ = Path(os.environ.get("LIQ_PROD", Path.home() / "prod/AuAu-RHIC_liqtest"))
AA_PARTONS = {  # window -> arm -> glob of the jet_frag files
    **{w: {"A′": f"{LIQ}/armA_low_rehad/{w}/*_hadrons_jet_frag.h5", "C": f"{LIQ}/armC_low/{w}/*_hadrons_jet_frag.h5"}
       for w in ("w7_9", "w9_11", "w11_15", "w15_20")},
    "w30_40": {"A′": f"{LIQ}/armA_rehad/*_hadrons_jet_frag.h5",
               "C": f"{LIQ}/armC_fix/AuAu_0_10_jet_liqC_seed410010[1-5]_hadrons_jet_frag.h5"},
}
PP19 = Path(os.environ.get("PP19_REHAD", Path.home() / "prod/AuAu-RHIC_runs/rehad/PP19"))
VARIANTS = {"shift on": "cl_shift", "shift off": "cl_noshift"}
WINDOWS = {"w7_9": (7, 9), "w9_11": (9, 11), "w11_15": (11, 15), "w15_20": (15, 20), "w30_40": (30, 40)}
YMAX = 1.0


def parton_gtz(h):
    """Per event: positive partons with |eta| < 1 above z = 0.3, 0.5 (h: an open jet_frag file)."""
    pth = h["units"]["pthat"][:]
    d = h["partons"]["data"][:]
    o = h["partons"]["offsets"][:]
    cols = list(h["partons"].attrs["columns"])
    px, py, pz = (d[:, cols.index(c)] for c in ("px", "py", "pz"))
    pt = np.hypot(px, py)
    eta = np.arcsinh(pz / np.maximum(pt, 1e-12))
    ev = np.repeat(np.arange(len(o) - 1), np.diff(o))
    ok = (d[:, cols.index("pstat")] >= 0) & (np.abs(eta) < 1.0)
    z = pt / pth[ev]
    return np.stack([np.bincount(ev[ok & (z > t)], minlength=len(o) - 1) for t in Z_THRESHOLDS], 1).astype(float)


def read_variant(vdir, block=2000):
    files = sorted(glob.glob(str(vdir / "pp19_icdecays*" / "*_hadrons_jet_frag.h5")))
    # sigma_gen and N_gen per PP19 window, over all files
    sig, ngen = {}, {}
    for f in files:
        with h5py.File(f, "r") as h:
            for (lo, hi), s, n in zip(h.attrs["pthat_bins"].tolist(), h.attrs["pthat_bin_sigma_gen"],
                                      h.attrs["pthat_bin_n_accepted"]):
                key = (float(lo), float(hi))
                sig.setdefault(key, []).append(float(s))
                ngen[key] = ngen.get(key, 0) + int(n)
    sig = {k: float(np.mean(v)) for k, v in sig.items()}
    wmax = max(hi for _, hi in WINDOWS.values())
    out = {k: [] for k in ("pthat", "w", "gtz", "zlead", "pgtz")}
    for f in files:
        with h5py.File(f, "r") as h:
            u = h["units"]
            pthat = u["pthat"][:]
            pbin = u["pthat_bin"][:]
            acc = (np.abs(u["parton_y_lead"][:]) < YMAX) | (np.abs(u["parton_y_sub"][:]) < YMAX)
            bins = [tuple(map(float, b)) for b in h.attrs["pthat_bins"].tolist()]
            pgtz = parton_gtz(h)
        w_ev = np.array([sig[bins[b]] / ngen[bins[b]] for b in pbin])
        sel = np.flatnonzero(acc & (pthat >= 7) & (pthat < wmax))
        rd = HadronFileReader(f, decay_to="auto")
        for s in range(0, len(sel), block):
            ev_sel = sel[s:s + block]
            ev, hb = hadron_block(rd, ev_sel.tolist(), 1.0, pthat[ev_sel])
            assert np.array_equal(ev, ev_sel), "event mismatch"
            out["pthat"].append(pthat[ev_sel])
            out["w"].append(w_ev[ev_sel])
            out["gtz"].append(hb["n_ch_gtz"])
            out["zlead"].append(hb["zlead_ch"])
            out["pgtz"].append(pgtz[ev_sel])
        rd.close()
        print(f"  {vdir.name} {Path(f).name}: {len(sel)} events selected", file=sys.stderr)
    return {k: np.concatenate(v) for k, v in out.items()}, len(files)


def wmean(x, w):
    sw = w.sum()
    m = (w[:, None] * x).sum(0) / sw if x.ndim == 2 else (w * x).sum() / sw
    d = x - m
    e = np.sqrt(((w[:, None] * d) ** 2).sum(0)) / sw if x.ndim == 2 else np.sqrt(((w * d) ** 2).sum()) / sw
    return m, e


def main():
    res = dict(description=__doc__.split("\n\n")[0], created=dt.datetime.now().isoformat(timespec="seconds"),
               source=str(PP19), cuts=dict(eta_max=1.0, parton_ymax=YMAX, parton_y_mode="any",
                                           decay_to="auto"),
               z_thresholds=list(Z_THRESHOLDS), edges=dict(zlead=ZLEAD_EDGES.tolist()), variants={})
    for label, sub in VARIANTS.items():
        d, nfiles = read_variant(PP19 / sub)
        vr = dict(files=nfiles, windows={})
        for wk, (lo, hi) in WINDOWS.items():
            m = (d["pthat"] >= lo) & (d["pthat"] < hi)
            gm, ge = wmean(d["gtz"][m], d["w"][m])
            zm, ze = wmean(d["zlead"][m], d["w"][m])
            pm, pe = wmean(d["pgtz"][m], d["w"][m])
            vr["windows"][wk] = dict(n_events=int(m.sum()),
                                     mean_pthat=float(np.average(d["pthat"][m], weights=d["w"][m])),
                                     n_ch_gtz={f">{t:g}": [float(gm[i]), float(ge[i])]
                                               for i, t in enumerate(Z_THRESHOLDS)},
                                     zlead_ch=dict(y=zm.tolist(), err=ze.tolist()),
                                     partons_gtz={f">{t:g}": [float(pm[i]), float(pe[i])]
                                                  for i, t in enumerate(Z_THRESHOLDS)})
            print(f"{label:9s} {wk:7s} {int(m.sum()):6d} ev  <pTHat> {vr['windows'][wk]['mean_pthat']:5.2f}  "
                  + "  ".join(f"z>{t:g} {gm[i]:.4f}±{ge[i]:.4f}" for i, t in enumerate(Z_THRESHOLDS)))
        res["variants"][label] = vr
    res["aa_partons"] = {}
    for wk, arms in AA_PARTONS.items():
        res["aa_partons"][wk] = {}
        for arm, pat in arms.items():
            files = sorted(glob.glob(pat))
            if not files:
                continue
            x = []
            for f in files:
                with h5py.File(f, "r") as h:
                    x.append(parton_gtz(h))
            x = np.concatenate(x)
            res["aa_partons"][wk][arm] = dict(
                n_events=len(x), files=len(files),
                partons_gtz={f">{t:g}": [float(x[:, i].mean()), float(x[:, i].std(ddof=1) / np.sqrt(len(x)))]
                             for i, t in enumerate(Z_THRESHOLDS)})
        pp = res["variants"]["shift on"]["windows"][wk]["partons_gtz"]
        print(f"partons {wk:7s} pp " + "  ".join(f"z{k} {v[0]:.3f}" for k, v in pp.items()) + " | " + " | ".join(
            f"{arm}/pp " + " ".join(f"{v['partons_gtz'][k][0] / pp[k][0]:.3f}" for k in pp)
            for arm, v in res["aa_partons"][wk].items()))
    out = HERE / "results" / "liq_cps_pp_ref.json"
    out.write_text(json.dumps(res, indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
