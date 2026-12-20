#!/usr/bin/env python
"""hist_relax_ufix: the hist_relax surfaces with each cell's u^mu re-interpolated from the
history in Milne components (u^tau, u^x, u^y, u^eta), instead of X-SCAPE's linear
interpolation of the Cartesian lab vz between eta_s grid points (which pulls the longitudinal
flow toward mid-rapidity by ~ deta^2 tanh(eta_s)/4).  pi^{mu nu} is re-projected to the new u.

    python ufix_variant.py SRC_DIR DATA_DIR OUT_DIR --files 0001
"""
import argparse
import os
import shutil
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ns_cellcheck as ns  # noqa: E402
import ns_relax as nr  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("src_dir")
    ap.add_argument("data_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--files", required=True)
    a = ap.parse_args()
    import h5py
    from pyglacier import h5_compression  # noqa: F401

    os.makedirs(a.out_dir, exist_ok=True)
    for w in a.files.split(","):
        fn = f"AuAu_0_10_jet_grid_{w}_particlize.h5"
        t0 = time.time()
        out = os.path.join(a.out_dir, fn)
        shutil.copyfile(os.path.join(a.src_dir, fn), out + ".part")
        pair = h5py.File(os.path.join(a.data_dir, fn.replace("_particlize.h5", ".h5")), "r")
        grid = {k: float(pair.attrs[k]) for k in ("tau_min", "dtau", "x_min", "dx", "y_min",
                                                   "dy", "eta_min", "deta")}
        dmax = 0.0
        with h5py.File(out + ".part", "r+") as f:
            col = {str(c): i for i, c in enumerate(f.attrs["surface_columns"])}
            bg_id = f["surface/bg/bg_id"][:]
            ucols = [col[k] for k in ("u0", "u1", "u2", "u3")]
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
                    _, u_h, _ = ns.history_at_cells(pair[arr_name][ev], nt, grid, tau, x, y, eta)
                    u_on = u_h.copy()
                    u_on[:, 3] *= tau
                    # renormalize u.u = 1 (interpolation of components)
                    nrm = np.sqrt(np.clip(u_on[:, 0] ** 2 - (u_on[:, 1:] ** 2).sum(1), 1e-12, None))
                    u_on /= nrm[:, None]
                    old = c64[:, ucols]
                    dy_old = np.arctanh(np.clip(old[:, 3] / old[:, 0], -0.999999, 0.999999))
                    dy_new = np.arctanh(np.clip(u_on[:, 3] / u_on[:, 0], -0.999999, 0.999999))
                    dmax = max(dmax, float(np.abs(dy_new - dy_old).mean()))
                    pi10 = np.stack([c64[:, col[s]] for s in ns.SHEAR])
                    pi_new = nr.project(pi10, u_on)
                    cells[:, ucols] = u_on.astype(np.float32)
                    for c, (m, n) in enumerate(ns.IDX):
                        cells[:, col[ns.SHEAR[c]]] = pi_new[:, m, n].astype(np.float32)
                    g["cells"][lo:hi] = cells
            f.attrs["hvs_variant"] = "hist_relax_ufix"
            f.attrs["ns_complete"] = True
        pair.close()
        os.replace(out + ".part", out)
        print(f"{fn}: u re-interpolated in Milne, max over units of <|dy change|> {dmax:.4f}, "
              f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
