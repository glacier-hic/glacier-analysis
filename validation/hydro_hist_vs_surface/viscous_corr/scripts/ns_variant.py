#!/usr/bin/env python
"""Particlize files of a hist_vs_surface variant with viscous terms from the stored history.

    python ns_variant.py VARIANT SRC_DIR DATA_DIR OUT_DIR [--files 0001,0002]

SRC_DIR holds the particlize files whose surfaces are kept (MUSIC's: DATA_DIR itself; the
history's: DATA_DIR/hist_vs_surface/hist), DATA_DIR the pair files.  Each file is copied
(same file_uuid, so iSS draws the reference's seeds) and its cells' viscous columns are
replaced:

    ref_nsbulk   MUSIC's surface, pi^{mu nu} = 0, Pi = Pi_NS          (vs ref_no_shear)
    hist_nsbulk  the history's surface, pi^{mu nu} = 0, Pi = Pi_NS    (vs ref_no_shear, ref)
    ref_relax    MUSIC's surface, pi and Pi relaxed along the history (ns_relax.py)   (vs ref)
    hist_relax   the history's surface, pi and Pi relaxed along the history         (vs ref)

Pi_NS = -zeta theta from the history's velocity gradients at each cell (ns_cellcheck.py).
"""
import argparse
import json
import os
import shutil
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ns_cellcheck as ns  # noqa: E402
import ns_relax as nr  # noqa: E402
from scipy.ndimage import map_coordinates  # noqa: E402

VARIANTS = {"ref_nsbulk": "Pi", "hist_nsbulk": "Pi", "ref_relax": "relax", "hist_relax": "relax"}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("variant", choices=sorted(VARIANTS))
    ap.add_argument("src_dir")
    ap.add_argument("data_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--files", default=None, help="comma-separated stems' indices, e.g. 0001")
    a = ap.parse_args()

    import h5py
    from pyglacier import h5_compression  # noqa: F401  (Blosc filter)

    os.makedirs(a.out_dir, exist_ok=True)
    srcs = sorted(f for f in os.listdir(a.src_dir) if f.endswith("_particlize.h5"))
    if a.files:
        want = a.files.split(",")
        srcs = [f for f in srcs if any(f"_{w}_particlize" in f for w in want)]
    for fn in srcs:
        t0 = time.time()
        src = os.path.join(a.src_dir, fn)
        out = os.path.join(a.out_dir, fn)
        pair_path = os.path.join(a.data_dir, fn.replace("_particlize.h5", ".h5"))
        if os.path.exists(out):
            with h5py.File(out, "r") as f:
                if f.attrs.get("ns_complete", False):
                    print(f"{fn}: complete, skipped", flush=True)
                    continue
        shutil.copyfile(src, out + ".part")
        pair = h5py.File(pair_path, "r")
        A = pair.attrs
        grid = {k: float(A[k]) for k in ("tau_min", "dtau", "x_min", "dx", "y_min", "dy",
                                          "eta_min", "deta")}
        par = ns.music_params(A)
        eos = nr.EosTab(nr.eos_path(A)) if VARIANTS[a.variant] == "relax" else None
        with h5py.File(out + ".part", "r+") as f:
            col = {str(c): i for i, c in enumerate(f.attrs["surface_columns"])}
            bg_id = f["surface/bg/bg_id"][:]
            n_cells = 0
            for leg in ("jet", "bg"):
                g = f[f"surface/{leg}"]
                off = g["offsets"][:]
                arr_name, nfo = (("arr", "ntau_freezeout") if leg == "jet"
                                 else ("arr_bg", "ntau_freezeout_bg"))
                for un in range(len(off) - 1):
                    lo, hi = int(off[un]), int(off[un + 1])
                    if hi == lo:
                        continue
                    ev = un if leg == "jet" else int(bg_id[un])
                    cells = g["cells"][lo:hi]
                    c64 = cells.astype(np.float64)
                    tau, x, y, eta = (c64[:, col[k]] for k in ("tau", "x", "y", "eta"))
                    nt = min(pair[arr_name].shape[-1], int(pair[nfo][ev]) + 1)
                    if VARIANTS[a.variant] == "relax":
                        rel = nr.relax_leg(pair[arr_name][ev][..., :nt], nt, grid, par, eos)
                        coords = np.stack([(x - grid["x_min"]) / grid["dx"],
                                           (y - grid["y_min"]) / grid["dy"],
                                           (eta - grid["eta_min"]) / grid["deta"],
                                           (tau - grid["tau_min"]) / grid["dtau"]])
                        vals = np.stack([map_coordinates(rel[c], coords, order=1,
                                                         mode="nearest") for c in range(11)])
                        del rel
                        u_c = c64[:, [col["u0"], col["u1"], col["u2"], col["u3"]]]
                        pi_r = nr.project(vals[:10], u_c)
                        for c, (m, n) in enumerate(ns.IDX):
                            cells[:, col[ns.SHEAR[c]]] = pi_r[:, m, n].astype(np.float32)
                        cells[:, col["Pi"]] = vals[10].astype(np.float32)
                        g["cells"][lo:hi] = cells
                        n_cells += hi - lo
                        continue
                    _, u_h, du = ns.history_at_cells(pair[arr_name][ev], nt, grid,
                                                      tau, x, y, eta)
                    T = c64[:, col["T"]]
                    s = (c64[:, col["e"]] + c64[:, col["P"]]) / np.maximum(T, 1e-6)
                    eta_v = ns.eta_over_s_sims(T, par["kink"], par["at_kink"], par["low"],
                                               par["high"]) * s
                    zeta_v = ns.zeta_over_s_sims(T, par["zmax"], par["Tpeak"], par["width"],
                                                 par["lam"]) * s
                    _, _, _, Pi = ns.ns_terms(tau, u_h, du, eta_v, zeta_v)
                    for name in ns.SHEAR:
                        cells[:, col[name]] = 0.0
                    cells[:, col["Pi"]] = (Pi * ns.HBARC).astype(np.float32)
                    g["cells"][lo:hi] = cells
                    n_cells += hi - lo
            settings = {"variant": a.variant, "reference": src, "pair_file": pair_path,
                        "viscous": ("pi = 0, Pi = -zeta theta (first-order NS from the history)"
                                    if VARIANTS[a.variant] == "Pi" else
                                    "pi, Pi relaxed along the history (ns_relax.py: tau_pi, "
                                    "delta_pipi, lambda_piPi, tau_Pi, delta_PiPi; pi = 0 at the "
                                    "first frame)"),
                        "transport": par}
            old = f.attrs.get("hvs_settings", None)
            if old is not None:
                try:
                    o = json.loads(old)
                    for k in ("lattice", "cap", "T_sw"):
                        if k in o:
                            settings[k] = o[k]
                except ValueError:
                    pass
            f.attrs["hvs_variant"] = a.variant
            f.attrs["hvs_settings"] = json.dumps(settings)
            f.attrs["ns_complete"] = True
        pair.close()
        os.replace(out + ".part", out)
        print(f"{fn}: {a.variant}, {n_cells} cells in {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
