#!/usr/bin/env python
"""Summary of ns_cellcheck npz files: Navier-Stokes from the history vs MUSIC's surface.
Weights: the freeze-out volume d^3sigma_mu u^mu (> 0) of each kept cell (random subsets,
equal per unit, so the weights are fair within a unit)."""
import glob
import json
import sys

import numpy as np

files = sorted(sys.argv[1:]) or sorted(glob.glob("ns_00*_bg.npz"))
d = {}
for f in files:
    z = np.load(f)
    for k in z.files:
        if z[k].ndim == 1 and z[k].dtype != object and z[k].shape[0] > 10:
            d.setdefault(k, []).append(z[k])
d = {k: np.concatenate(v) for k, v in d.items()}
inside = d["inside"].astype(bool)
w0 = np.where(inside, np.clip(d["V"], 0, None), 0.0)
epP = d["epP"]
pm, pn, px = d["pp_m"], d["pp_n"], d["pp_x"]
print(f"files {len(files)}, kept cells {len(w0)}, inside the history "
      f"{inside.mean():.4f} (V-weighted {np.sum(np.clip(d['V'],0,None)*inside)/np.sum(np.clip(d['V'],0,None)):.4f})")


def stats(sel, label):
    w = w0 * sel
    if w.sum() == 0:
        return
    W = w.sum()
    m = lambda q: np.sum(w * q) / W
    Pi_m, Pi_n = d["Pi_m"], d["Pi_ns"]
    # least-squares scales (what one factor would make NS reproduce MUSIC)
    kPi = np.sum(w * Pi_m * Pi_n) / np.sum(w * Pi_n ** 2)
    kpi = np.sum(w * px) / np.sum(w * pn)
    # residual after the scale, relative to MUSIC's own size
    rPi = np.sqrt(np.sum(w * (Pi_m - kPi * Pi_n) ** 2) / np.sum(w * Pi_m ** 2))
    rpi = np.sqrt(np.sum(w * (pm - 2 * kpi * px + kpi ** 2 * pn)) / np.sum(w * pm))
    rPi1 = np.sqrt(np.sum(w * (Pi_m - Pi_n) ** 2) / np.sum(w * Pi_m ** 2))
    rpi1 = np.sqrt(np.sum(w * (pm - 2 * px + pn)) / np.sum(w * pm))
    ok = (pm > 1e-6 * epP**2) & (pn > 1e-6 * epP**2)
    cos = np.sum(w * ok * px / np.sqrt(np.where(ok, pm * pn, 1.0))) / np.sum(w * ok)
    print(f"{label:22s} V {W / w0.sum():6.3f} | Pi/(e+P) M {m(Pi_m / epP):+.4f} NS {m(Pi_n / epP):+.4f}"
          f" k {kPi:5.2f} res {rPi1:4.2f}->{rPi:4.2f} | |pi|/(e+P) M {m(np.sqrt(np.clip(pm,0,None)) / epP):.4f}"
          f" NS {m(np.sqrt(np.clip(pn,0,None)) / epP):.4f} cos {cos:5.3f} k {kpi:5.2f} res {rpi1:4.2f}->{rpi:4.2f}")


tau, eta, uT, T = d["tau"], np.abs(d["eta"]), d["uT"], d["T"]
stats(np.ones_like(tau, bool), "all")
stats(eta < 1, "|eta_s| < 1")
print("-- |eta_s| < 1, by tau [fm/c]")
for lo, hi in [(0, 1.0), (1.0, 2), (2, 4), (4, 6), (6, 8), (8, 12), (12, 30)]:
    stats((eta < 1) & (tau >= lo) & (tau < hi), f"tau {lo:4.1f}-{hi:4.1f}")
print("-- |eta_s| < 1, by u_T")
for lo, hi in [(0, 0.3), (0.3, 0.6), (0.6, 0.9), (0.9, 1.2), (1.2, 5)]:
    stats((eta < 1) & (uT >= lo) & (uT < hi), f"u_T {lo:.1f}-{hi:.1f}")
print("-- by |eta_s|")
for lo, hi in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 4.85)]:
    stats((eta >= lo) & (eta < hi), f"|eta_s| {lo}-{hi}")
print("-- |eta_s| < 1, by T (low-temperature cells at tau_0 have T < T_sw)")
for lo, hi in [(0, 0.14), (0.14, 0.149), (0.149, 0.151), (0.151, 1)]:
    stats((eta < 1) & (T >= lo) & (T < hi), f"T {lo:.3f}-{hi:.3f}")
print("-- components at |eta_s| < 1: V-weighted slope M vs NS and correlation")
sel = (eta < 1) & inside
w = w0 * sel
for c in ("pi00", "pi01", "pi02", "pi03", "pi11", "pi12", "pi13", "pi22", "pi23", "pi33"):
    a, b = d[f"pim_{c}"], d[f"pins_{c}"]
    k = np.sum(w * a * b) / np.sum(w * b * b)
    ma, mb = np.sum(w * a) / w.sum(), np.sum(w * b) / w.sum()
    r = np.sum(w * (a - ma) * (b - mb)) / np.sqrt(np.sum(w * (a - ma) ** 2) * np.sum(w * (b - mb) ** 2))
    print(f"  {c}: k {k:5.2f}  r {r:5.3f}  <M> {ma:+.5f}  <NS> {mb:+.5f}")
