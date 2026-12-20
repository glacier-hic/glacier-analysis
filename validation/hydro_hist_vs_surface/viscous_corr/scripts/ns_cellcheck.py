#!/usr/bin/env python
"""Step 1a of hist_ns: first-order (Navier-Stokes) viscous terms from the stored hydro
history, compared cell by cell with what MUSIC wrote on its own freeze-out surface.

For every cell of MUSIC's surface (particlize file, leg bg or jet) the history's velocity
gradients are interpolated to the cell and

    Pi_NS     = -zeta theta,          zeta = (zeta/s)(T) (e+P)/T
    pi_NS^mn  = 2 eta sigma^mn,       eta  = (eta/s)(T) (e+P)/T

with MUSIC's parametrization 3 for both (transport_coeffs.cpp, the production XML's values),
in MUSIC's surface basis (Milne, orthonormal: the eta components carry tau), GeV/fm^3.
Metric (+,-,-,-).  Nothing is written into any repository; results go to --out (npz).

    python ns_cellcheck.py PAIR.h5 PARTICLIZE.h5 --leg bg --units 0-2 --out ns_0001.npz
"""
import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.ndimage import map_coordinates

HBARC = 0.19733


# ── MUSIC's transport coefficients, parametrization 3 (transport_coeffs.cpp) ────────────
def eta_over_s_sims(T, kink=0.206, at_kink=0.108, low=-1.999, high=1.999):
    e = np.where(T < kink, at_kink + low * (T - kink), at_kink + high * (T - kink))
    return np.maximum(e, 1e-3)


def zeta_over_s_sims(T, zmax=0.092, Tpeak=0.180, width=0.067, lam=-0.8):
    d = T - Tpeak
    sign = np.sign(d)
    r = d / (width * (lam * sign + 1))
    return zmax / (1 + r * r)


def music_params(pair_attrs):
    """The production XML's MUSIC values (first <MUSIC> block), with the defaults above."""
    import re
    x = str(pair_attrs.get("prod_user_xml", ""))
    m = re.search(r"<MUSIC>.*?</MUSIC>", x, re.S)
    blk = m.group(0) if m else ""

    def get(tag, default):
        mm = re.search(rf"<{tag}>\s*([^<\s]+)\s*</{tag}>", blk)
        return float(mm.group(1)) if mm else default
    p = {"shear_T": get("T_dependent_Shear_to_S_ratio", 3),
         "kink": get("shear_viscosity_3_T_kink_in_GeV", 0.206),
         "at_kink": get("shear_viscosity_3_at_kink", 0.108),
         "low": get("shear_viscosity_3_low_T_slope_in_GeV", -1.999),
         "high": get("shear_viscosity_3_high_T_slope_in_GeV", 1.999),
         "bulk_T": get("temperature_dependent_bulk_viscosity", 3),
         "zmax": get("bulk_viscosity_3_max", 0.092),
         "Tpeak": get("bulk_viscosity_3_T_peak_in_GeV", 0.180),
         "width": get("bulk_viscosity_3_width_in_GeV", 0.067),
         "lam": get("bulk_viscosity_3_lambda_asymm", -0.8)}
    if p["shear_T"] != 3 or p["bulk_T"] != 3:
        sys.exit(f"ns_cellcheck: only parametrization 3 is implemented, got {p}")
    return p


# ── the history's gradients at the surface cells ────────────────────────────────────────
def u_milne_contra(vx, vy, vz, eta):
    """u^mu = (u^tau, u^x, u^y, u^eta*tau) from Cartesian lab velocities (as make_surfaces)."""
    v2 = np.minimum(vx * vx + vy * vy + vz * vz, 1 - 1e-10)
    g = 1 / np.sqrt(1 - v2)
    ch, sh = np.cosh(eta), np.sinh(eta)
    return g * (ch - vz * sh), g * vx, g * vy, g * (vz * ch - sh)


def history_at_cells(leg_arr, nt, grid, tau, x, y, eta):
    """Interpolate u^mu (contravariant Milne, u^eta without tau) and its 16 partial
    derivatives d_alpha u^nu (alpha = tau, x, y, eta) to the cells, plus e.
    leg_arr: (4, nx, ny, neta, ntau).  Returns e (N,), u (N,4), du (N,4,4) [alpha, nu]."""
    a = leg_arr[..., :nt].astype(np.float32)
    nx, ny, neta, _ = a.shape[1:]
    xs = grid["x_min"] + grid["dx"] * np.arange(nx)
    ys = grid["y_min"] + grid["dy"] * np.arange(ny)
    es = grid["eta_min"] + grid["deta"] * np.arange(neta)
    ts = grid["tau_min"] + grid["dtau"] * np.arange(nt)
    ETA = es[None, None, :, None].astype(np.float32)
    TAU = ts[None, None, None, :].astype(np.float32)
    ut, ux, uy, uz = u_milne_contra(a[1], a[2], a[3], ETA)
    ueta = uz / TAU                                     # u^eta (1/fm)
    comps = (ut, ux, uy, ueta)
    # fractional indices of the cells (axes x, y, eta, tau)
    coords = np.stack([(x - grid["x_min"]) / grid["dx"], (y - grid["y_min"]) / grid["dy"],
                       (eta - grid["eta_min"]) / grid["deta"],
                       (tau - grid["tau_min"]) / grid["dtau"]])

    def at(f):
        return map_coordinates(f, coords, order=1, mode="nearest")
    e = at(a[0])
    u = np.stack([at(c) for c in comps], axis=-1)
    du = np.empty((len(tau), 4, 4), dtype=np.float64)
    spacing = {0: (3, grid["dtau"]), 1: (0, grid["dx"]), 2: (1, grid["dy"]),
               3: (2, grid["deta"])}                     # alpha -> (array axis, step)
    for nu, c in enumerate(comps):
        for alpha, (ax, h) in spacing.items():
            du[:, alpha, nu] = at(np.gradient(c, h, axis=ax))
    return e, u, du


def ns_terms(tau, u, du, eta_v, zeta_v):
    """theta, sigma (orthonormal Milne, 4x4) and pi_NS, Pi_NS in 1/fm^4 (times hbarc ->
    GeV/fm^3 outside).  u: contravariant with u^eta (no tau); du[alpha, nu] = d_alpha u^nu."""
    N = len(tau)
    D = du.copy()
    ut, ue = u[:, 0], u[:, 3]
    # Christoffels of ds^2 = dtau^2 - dx^2 - dy^2 - tau^2 deta^2
    D[:, 3, 0] += tau * ue          # Gamma^tau_{eta eta} u^eta
    D[:, 0, 3] += ue / tau          # Gamma^eta_{tau eta} u^eta
    D[:, 3, 3] += ut / tau          # Gamma^eta_{eta tau} u^tau
    theta = np.einsum("naa->n", D)
    ginv = np.zeros((N, 4, 4))
    ginv[:, 0, 0] = 1
    ginv[:, 1, 1] = ginv[:, 2, 2] = -1
    ginv[:, 3, 3] = -1 / tau ** 2
    Delta = ginv - u[:, :, None] * u[:, None, :]
    # Delta^nu_beta = delta - u_beta u^nu (u_beta = g_bb u^b): projects the second index too,
    # so sigma stays transverse and traceless where interpolated gradients break u.du = 0
    gdiag = np.stack([np.ones(N), -np.ones(N), -np.ones(N), -tau ** 2], axis=1)
    u_low = u * gdiag
    Pmix = np.eye(4)[None] - u_low[:, :, None] * u[:, None, :]   # [beta, nu]
    B = np.einsum("nma,nab,nbv->nmv", Delta, D, Pmix)  # Delta^{mu a} D_a u^b Delta_b^nu
    trB = np.einsum("nmv,nmv->n", B, gdiag[:, :, None] * np.ones((1, 1, 4))
                    * np.eye(4)[None])                 # g_{mu nu} B^{mu nu}
    sigma = 0.5 * (B + B.transpose(0, 2, 1)) - Delta * trB[:, None, None] / 3
    # to the orthonormal basis: each eta index times tau
    L = np.ones((N, 4))
    L[:, 3] = tau
    sigma_on = sigma * L[:, :, None] * L[:, None, :]
    pi = 2 * eta_v[:, None, None] * sigma_on
    Pi = -zeta_v * theta
    return theta, sigma_on, pi, Pi


SHEAR = ("pi00", "pi01", "pi02", "pi03", "pi11", "pi12", "pi13", "pi22", "pi23", "pi33")
IDX = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
G = np.diag([1.0, -1.0, -1.0, -1.0])


def full(cells, col):
    p = np.zeros((len(cells), 4, 4))
    for name, (m, n) in zip(SHEAR, IDX):
        p[:, m, n] = p[:, n, m] = cells[:, col[name]]
    return p


def contract(a, b):
    """a^{mn} b_{mn} with the orthonormal metric."""
    g = np.diag(G)
    return np.einsum("nij,nij,i,j->n", a, b, g, g)


def parse_units(spec, n):
    if spec in (None, "all"):
        return list(range(n))
    out = []
    for part in spec.split(","):
        if "-" in part:
            lo, hi = part.split("-")
            out += list(range(int(lo), int(hi) + 1))
        else:
            out.append(int(part))
    return [u for u in out if u < n]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pair")
    ap.add_argument("particlize")
    ap.add_argument("--leg", default="bg", choices=("bg", "jet"))
    ap.add_argument("--units", default="0")
    ap.add_argument("--out", required=True)
    ap.add_argument("--keep", type=int, default=200000,
                    help="cells per unit kept in the npz (random subset)")
    a = ap.parse_args()

    import h5py
    from pyglacier.particlize_h5 import ParticlizeFile

    pf = ParticlizeFile(a.particlize)
    col = {str(c): i for i, c in enumerate(pf.attrs["surface_columns"])}
    pair = h5py.File(a.pair, "r")
    A = pair.attrs
    grid = {k: float(A[k]) for k in ("tau_min", "dtau", "x_min", "dx", "y_min", "dy",
                                      "eta_min", "deta")}
    par = music_params(A)
    if a.leg == "bg":
        n_units, bg_id = pf.bg_units()
        arr_name, nfo_name = "arr_bg", "ntau_freezeout_bg"
    else:
        n_units, bg_id = pf.nevents, None
        arr_name, nfo_name = "arr", "ntau_freezeout"
    units = parse_units(a.units, n_units)
    rng = np.random.default_rng(1)
    store = {}
    rows = []
    for un in units:
        t0 = time.time()
        ev = int(bg_id[un]) if a.leg == "bg" else un
        cells = np.asarray(pf.surface_unit(a.leg, un), dtype=np.float64)
        nt = min(pair[arr_name].shape[-1], int(pair[nfo_name][ev]) + 1)
        leg_arr = pair[arr_name][ev]
        tau, x, y, eta = (cells[:, col[k]] for k in ("tau", "x", "y", "eta"))
        e_h, u_h, du = history_at_cells(leg_arr, nt, grid, tau, x, y, eta)
        del leg_arr
        T = cells[:, col["T"]]
        epP = cells[:, col["e"]] + cells[:, col["P"]]          # GeV/fm^3
        s = epP / np.maximum(T, 1e-6)                          # 1/fm^3
        eta_v = eta_over_s_sims(T, par["kink"], par["at_kink"], par["low"], par["high"]) * s
        zeta_v = zeta_over_s_sims(T, par["zmax"], par["Tpeak"], par["width"], par["lam"]) * s
        theta, sig, pi_ns, Pi_ns = ns_terms(tau, u_h, du, eta_v, zeta_v)
        pi_ns *= HBARC                                         # -> GeV/fm^3
        Pi_ns *= HBARC
        pi_m = full(cells, col)
        Pi_m = cells[:, col["Pi"]]
        u_m = cells[:, [col["u0"], col["u1"], col["u2"], col["u3"]]]
        ds = cells[:, [col["ds0"], col["ds1"], col["ds2"], col["ds3"]]]
        V = np.sum(ds * u_m, axis=1)
        # history u in the orthonormal basis, vs MUSIC's cell u
        u_h_on = u_h.copy()
        u_h_on[:, 3] *= tau
        inside = ((tau >= grid["tau_min"]) & (np.abs(eta) <= -grid["eta_min"])
                  & (np.abs(x) <= -grid["x_min"]) & (np.abs(y) <= -grid["y_min"]))
        pp_m = contract(pi_m, pi_m)
        pp_n = contract(pi_ns, pi_ns)
        pp_x = contract(pi_m, pi_ns)
        uT = np.hypot(u_m[:, 1], u_m[:, 2])
        keep = rng.choice(len(cells), size=min(a.keep, len(cells)), replace=False)
        rec = {"tau": tau, "x": x, "y": y, "eta": eta, "T": T, "epP": epP, "V": V, "uT": uT,
               "inside": inside, "theta": theta, "Pi_m": Pi_m, "Pi_ns": Pi_ns,
               "pp_m": pp_m, "pp_n": pp_n, "pp_x": pp_x,
               "e_hist": e_h, "e_m": cells[:, col["e"]],
               "du_dot": np.einsum("ni,ni,i->n", u_h_on, u_m, np.diag(G))}
        for c in range(10):
            m, n = IDX[c]
            rec[f"pim_{SHEAR[c]}"] = pi_m[:, m, n]
            rec[f"pins_{SHEAR[c]}"] = pi_ns[:, m, n]
        for k, v in rec.items():
            store.setdefault(k, []).append(np.asarray(v)[keep])
        store.setdefault("unit", []).append(np.full(len(keep), un))
        # quick per-unit numbers: V-weighted at |eta_s| < 1, inside the history
        w = np.where(inside & (np.abs(eta) < 1), np.clip(V, 0, None), 0)
        wm = lambda q: float(np.sum(w * q) / np.sum(w))
        r = {"unit": un, "event": ev, "n_cells": len(cells), "inside": float(inside.mean()),
             "Pi_m/(e+P)": wm(Pi_m / epP), "Pi_ns/(e+P)": wm(Pi_ns / epP),
             "corr_Pi": float(np.corrcoef(Pi_m[w > 0], Pi_ns[w > 0])[0, 1]),
             "|pi_m|/(e+P)": wm(np.sqrt(np.clip(pp_m, 0, None)) / epP),
             "|pi_ns|/(e+P)": wm(np.sqrt(np.clip(pp_n, 0, None)) / epP),
             "cos(pi_m,pi_ns)": wm(pp_x / np.sqrt(np.clip(pp_m * pp_n, 1e-30, None))),
             "u_h.u_m": wm(rec["du_dot"]), "s": round(time.time() - t0, 1)}
        rows.append(r)
        print(json.dumps(r), flush=True)
    np.savez_compressed(a.out, **{k: np.concatenate(v) for k, v in store.items()},
                        rows=json.dumps(rows), params=json.dumps(par),
                        grid=json.dumps(grid), leg=a.leg,
                        pair=os.path.abspath(a.pair), particlize=os.path.abspath(a.particlize))
    print("wrote", a.out)


if __name__ == "__main__":
    main()
