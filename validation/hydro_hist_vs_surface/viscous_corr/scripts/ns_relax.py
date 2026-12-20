#!/usr/bin/env python
"""Step 1b: relaxed viscous terms from the stored history, compared cell by cell with MUSIC's
surface (same output keys as ns_cellcheck.py, so ns_summary.py reads both).

Navier-Stokes overshoots pi early (tau_pi ~ 1.5 fm/c at T_sw).  Here pi^{mu nu} (orthonormal
Milne components) and Pi are evolved through the stored frames with MUSIC's relaxation
equations, first order plus the delta terms MUSIC keeps:

    tau_pi D pi  = 2 eta sigma - pi (1 + delta_pipi tau_pi theta),   delta_pipi = 4/3
    tau_Pi D Pi  = -zeta theta - Pi (1 + delta_PiPi tau_Pi theta),   delta_PiPi = 2/3

tau_pi = 5 eta/(e+P), tau_Pi = (1/14.55) zeta / ((1/3 - c_s^2)^2 (e+P)), both clamped to
[3 * 0.02, 10] fm/c as in MUSIC.  D = u.d: semi-Lagrangian advection with v = u^i/u^tau over
one frame, then exact exponential relaxation to the target over dtau/u^tau.  Left out:
tau_pipi, phi7, lambda_{Pi pi}, vorticity (lambda_{pi Pi} = 6/5 is kept); Christoffel terms of the tensor transport.
pi starts at 0 on the first stored frame (--init ns: at its NS value).  At the surface the
interpolated pi is projected transverse and traceless to the cell's u, as MUSIC does.

    python ns_relax.py PAIR.h5 PARTICLIZE.h5 --leg bg --units all --out relax_0001_bg.npz
"""
import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.ndimage import map_coordinates

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ns_cellcheck as ns  # noqa: E402

DTAU_MUSIC = 0.02
DELTA_PIPI, DELTA_BB = 4.0 / 3.0, 2.0 / 3.0
BULK_RELAX = 1.0 / 14.55
LAMBDA_PIPI_B = 6.0 / 5.0   # lambda_{pi Pi}: shear-bulk coupling (MUSIC: -lambda tau_pi Pi sigma_M)
COUPLE = 1.0                # --no-coupling sets 0
IDX = ns.IDX


class EosTab:
    def __init__(self, path):
        e, P, s, T = np.fromfile(path, dtype="<f8").reshape(-1, 4).T
        self.e, self.P, self.T = e, P, T
        self.cs2 = np.gradient(P, e)

    def T_of_e(self, e):
        return np.interp(e, self.e, self.T)

    def P_of_e(self, e):
        return np.interp(e, self.e, self.P)

    def cs2_of_e(self, e):
        return np.interp(e, self.e, self.cs2)


def eos_path(attrs):
    tabs = {"9": "hrg_hotqcd_eos_binary.dat", "91": "hrg_hotqcd_eos_SMASH_binary.dat"}
    from pyglacier import paths
    return os.path.join(str(paths.build_dir()), "EOS", "hotQCD", tabs[str(attrs["eos"]).strip()])


def frame_fields(a, grid, k, par, eos):
    """At frame k on the whole grid: u (orthonormal), v (dx/dtau, dy/dtau, deta/dtau),
    pi_NS target pieces and relaxation rates.  a: (4, nx, ny, neta, nt) float32."""
    nx, ny, neta, nt = a.shape[1:]
    tau = grid["tau_min"] + grid["dtau"] * k
    es = (grid["eta_min"] + grid["deta"] * np.arange(neta))[None, None, :]

    def u_of(kk):
        ut, ux, uy, uz = ns.u_milne_contra(a[1, ..., kk], a[2, ..., kk], a[3, ..., kk], es)
        return np.stack([ut, ux, uy, uz / (grid["tau_min"] + grid["dtau"] * kk)])  # u^eta
    k0, k1 = max(k - 1, 0), min(k + 1, nt - 1)
    U = u_of(k).astype(np.float64)
    dU_dt = (u_of(k1) - u_of(k0)) / (grid["dtau"] * (k1 - k0))
    N = nx * ny * neta
    du = np.empty((N, 4, 4))
    for nu in range(4):
        du[:, 0, nu] = dU_dt[nu].ravel()
        du[:, 1, nu] = np.gradient(U[nu], grid["dx"], axis=0).ravel()
        du[:, 2, nu] = np.gradient(U[nu], grid["dy"], axis=1).ravel()
        du[:, 3, nu] = np.gradient(U[nu], grid["deta"], axis=2).ravel()
    u = U.reshape(4, N).T
    e = np.clip(a[0, ..., k].astype(np.float64).ravel(), 1e-8, None)
    T = np.maximum(eos.T_of_e(e), 1e-4)
    epP = e + eos.P_of_e(e)
    s = epP / T
    etas = ns.eta_over_s_sims(T, par["kink"], par["at_kink"], par["low"], par["high"])
    zetas = ns.zeta_over_s_sims(T, par["zmax"], par["Tpeak"], par["width"], par["lam"])
    eta_v, zeta_v = etas * s, zetas * s                          # 1/fm^3
    tauv = np.full(N, tau)
    theta, sigma_on, pi_ns, Pi_ns = ns.ns_terms(tauv, u, du, eta_v, zeta_v)   # 1/fm^4
    hbarc = ns.HBARC
    # relaxation times [fm/c]: eta/(e+P) in fm (e+P in 1/fm^4 = GeV/fm^3 / hbarc)
    tau_pi = np.clip(5 * eta_v / (epP / hbarc), 3 * DTAU_MUSIC, 10.0)
    cs2 = eos.cs2_of_e(e)
    tau_Pi = np.clip(BULK_RELAX / np.maximum(1 / 3 - cs2, 1e-3) ** 2 * zeta_v / (epP / hbarc),
                     3 * DTAU_MUSIC, 10.0)
    v = np.stack([u[:, 1] / u[:, 0], u[:, 2] / u[:, 0], u[:, 3] / u[:, 0]])
    pi10 = np.stack([pi_ns[:, m, n] for m, n in IDX]) * hbarc     # GeV/fm^3
    sig10 = np.stack([sigma_on[:, m, n] for m, n in IDX])          # 1/fm
    return {"u0": u[:, 0], "theta": theta, "pi_ns": pi10, "sigma": sig10,
            "Pi_ns": Pi_ns * hbarc,
            "tau_pi": tau_pi, "tau_Pi": tau_Pi, "v": v, "shape": (nx, ny, neta)}


def relax_leg(a, nt, grid, par, eos, init="zero"):
    """Evolve pi (10 comps) and Pi over frames 0..nt-1.  Returns arrays (11, nx, ny, neta, nt)
    float32: the relaxed pi (10) and Pi, and the same for NS (for reference)."""
    nx, ny, neta = a.shape[1:4]
    out = np.zeros((11, nx, ny, neta, nt), dtype=np.float32)
    f = frame_fields(a, grid, 0, par, eos)
    if init == "ns":
        pi = f["pi_ns"].copy()
        Pi = f["Pi_ns"].copy()
    else:
        pi = np.zeros((10, nx * ny * neta))
        Pi = np.zeros(nx * ny * neta)
    out[:10, ..., 0] = pi.reshape(10, nx, ny, neta)
    out[10, ..., 0] = Pi.reshape(nx, ny, neta)
    ix, iy, ie = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(neta), indexing="ij")
    dt = grid["dtau"]
    for k in range(1, nt):
        # advect the old values: semi-Lagrangian, velocity of the old frame
        back = np.stack([ix - f["v"][0].reshape(nx, ny, neta) * dt / grid["dx"],
                         iy - f["v"][1].reshape(nx, ny, neta) * dt / grid["dy"],
                         ie - f["v"][2].reshape(nx, ny, neta) * dt / grid["deta"]])
        pi = np.stack([map_coordinates(pi[c].reshape(nx, ny, neta), back, order=1,
                                       mode="nearest").ravel() for c in range(10)])
        Pi = map_coordinates(Pi.reshape(nx, ny, neta), back, order=1, mode="nearest").ravel()
        f = frame_fields(a, grid, k, par, eos)
        # Pi first: rate (1 + delta tau_Pi theta)/tau_Pi toward -zeta theta / (1 + ...)
        g_b = np.maximum(1 + DELTA_BB * f["tau_Pi"] * f["theta"], 0.1)
        tgtb = f["Pi_ns"] / g_b
        decb = np.exp(-dt * g_b / (f["u0"] * f["tau_Pi"]))
        Pi = tgtb + (Pi - tgtb) * decb
        # pi: toward (2 eta + lambda_piPi tau_pi Pi) sigma / (1 + delta tau_pi theta)
        g_pi = np.maximum(1 + DELTA_PIPI * f["tau_pi"] * f["theta"], 0.1)
        tgt = (f["pi_ns"] + LAMBDA_PIPI_B * COUPLE * f["tau_pi"] * Pi * f["sigma"]) / g_pi
        dec = np.exp(-dt * g_pi / (f["u0"] * f["tau_pi"]))
        pi = tgt + (pi - tgt) * dec
        out[:10, ..., k] = pi.reshape(10, nx, ny, neta)
        out[10, ..., k] = Pi.reshape(nx, ny, neta)
    return out


def project(pi10, u_on):
    """Transverse-traceless projection of pi (orthonormal) to u (orthonormal), per cell."""
    N = len(u_on)
    p = np.zeros((N, 4, 4))
    for c, (m, n) in enumerate(IDX):
        p[:, m, n] = p[:, n, m] = pi10[c]
    g = np.diag([1.0, -1, -1, -1])
    ul = u_on * np.diag(g)
    D = g[None] - u_on[:, :, None] * u_on[:, None, :]         # Delta^{mu nu}
    Dm = np.eye(4)[None] - u_on[:, :, None] * ul[:, None, :]  # Delta^mu_alpha
    q = np.einsum("nma,nab,nvb->nmv", Dm, p, Dm)
    tr = np.einsum("nii,i->n", q, np.diag(g))
    return q - D * tr[:, None, None] / 3


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pair")
    ap.add_argument("particlize")
    ap.add_argument("--leg", default="bg", choices=("bg", "jet"))
    ap.add_argument("--units", default="0")
    ap.add_argument("--init", default="zero", choices=("zero", "ns"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--keep", type=int, default=100000)
    ap.add_argument("--no-coupling", action="store_true", dest="no_coupling")
    a = ap.parse_args()
    global COUPLE
    COUPLE = 0.0 if a.no_coupling else 1.0

    import h5py
    from pyglacier.particlize_h5 import ParticlizeFile

    pf = ParticlizeFile(a.particlize)
    col = {str(c): i for i, c in enumerate(pf.attrs["surface_columns"])}
    pair = h5py.File(a.pair, "r")
    A = pair.attrs
    grid = {k: float(A[k]) for k in ("tau_min", "dtau", "x_min", "dx", "y_min", "dy",
                                      "eta_min", "deta")}
    par = ns.music_params(A)
    eos = EosTab(eos_path(A))
    if a.leg == "bg":
        n_units, bg_id = pf.bg_units()
        arr_name, nfo_name = "arr_bg", "ntau_freezeout_bg"
    else:
        n_units, bg_id = pf.nevents, None
        arr_name, nfo_name = "arr", "ntau_freezeout"
    units = ns.parse_units(a.units, n_units)
    rng = np.random.default_rng(1)
    store, rows = {}, []
    G = np.diag([1.0, -1, -1, -1])
    for un in units:
        t0 = time.time()
        ev = int(bg_id[un]) if a.leg == "bg" else un
        cells = np.asarray(pf.surface_unit(a.leg, un), dtype=np.float64)
        nt = min(pair[arr_name].shape[-1], int(pair[nfo_name][ev]) + 1)
        arr = pair[arr_name][ev][..., :nt]
        relaxed = relax_leg(arr, nt, grid, par, eos, a.init)
        t_relax = time.time() - t0
        tau, x, y, eta = (cells[:, col[k]] for k in ("tau", "x", "y", "eta"))
        coords = np.stack([(x - grid["x_min"]) / grid["dx"], (y - grid["y_min"]) / grid["dy"],
                           (eta - grid["eta_min"]) / grid["deta"],
                           (tau - grid["tau_min"]) / grid["dtau"]])
        vals = np.stack([map_coordinates(relaxed[c], coords, order=1, mode="nearest")
                         for c in range(11)])
        del relaxed
        u_m = cells[:, [col["u0"], col["u1"], col["u2"], col["u3"]]]
        pi_r = project(vals[:10], u_m)
        Pi_r = vals[10]
        pi_m = ns.full(cells, col)
        Pi_m = cells[:, col["Pi"]]
        epP = cells[:, col["e"]] + cells[:, col["P"]]
        ds = cells[:, [col["ds0"], col["ds1"], col["ds2"], col["ds3"]]]
        V = np.sum(ds * u_m, axis=1)
        inside = ((tau >= grid["tau_min"]) & (np.abs(eta) <= -grid["eta_min"])
                  & (np.abs(x) <= -grid["x_min"]) & (np.abs(y) <= -grid["y_min"]))
        pp_m, pp_n, pp_x = ns.contract(pi_m, pi_m), ns.contract(pi_r, pi_r), ns.contract(pi_m, pi_r)
        keep = rng.choice(len(cells), size=min(a.keep, len(cells)), replace=False)
        rec = {"tau": tau, "x": x, "y": y, "eta": eta, "T": cells[:, col["T"]], "epP": epP,
               "V": V, "uT": np.hypot(u_m[:, 1], u_m[:, 2]), "inside": inside,
               "Pi_m": Pi_m, "Pi_ns": Pi_r, "pp_m": pp_m, "pp_n": pp_n, "pp_x": pp_x}
        for c, (m, n) in enumerate(IDX):
            rec[f"pim_{ns.SHEAR[c]}"] = pi_m[:, m, n]
            rec[f"pins_{ns.SHEAR[c]}"] = pi_r[:, m, n]
        for k, v in rec.items():
            store.setdefault(k, []).append(np.asarray(v)[keep])
        store.setdefault("unit", []).append(np.full(len(keep), un))
        w = np.where(inside & (np.abs(eta) < 1), np.clip(V, 0, None), 0)
        wm = lambda q: float(np.sum(w * q) / np.sum(w))
        r = {"unit": un, "event": ev, "Pi_m/(e+P)": wm(Pi_m / epP), "Pi_r/(e+P)": wm(Pi_r / epP),
             "|pi_m|/(e+P)": wm(np.sqrt(np.clip(pp_m, 0, None)) / epP),
             "|pi_r|/(e+P)": wm(np.sqrt(np.clip(pp_n, 0, None)) / epP),
             "s_relax": round(t_relax, 1), "s": round(time.time() - t0, 1)}
        rows.append(r)
        print(json.dumps(r), flush=True)
    np.savez_compressed(a.out, **{k: np.concatenate(v) for k, v in store.items()},
                        rows=json.dumps(rows), params=json.dumps(par), init=a.init)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
