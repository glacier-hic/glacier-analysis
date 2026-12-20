#!/usr/bin/env python
"""HistoryViscous GPU (opt-in) against CPU on MUSIC's own cells of one event, and the time of
both, also on the history's own surface.

    PYTHONPATH=<glacier worktree>/python python gpu_vs_cpu.py PAIR PARTICLIZE EOS_TABLE [UNIT]
"""
import os
import sys
import time

import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ns_cellcheck as ns  # noqa: E402
from pyglacier import pyjetscape_core as core  # noqa: E402
from pyglacier.particlize_h5 import ParticlizeFile  # noqa: E402

pair_path, part_path, eos_path = sys.argv[1:4]
unit = int(sys.argv[4]) if len(sys.argv) > 4 else 0
pf = ParticlizeFile(part_path)
col = {str(c): i for i, c in enumerate(pf.attrs["surface_columns"])}
pair = h5py.File(pair_path, "r")
A = pair.attrs
grid = {k: float(A[k]) for k in ("tau_min", "dtau", "x_min", "dx", "y_min", "dy", "eta_min", "deta")}
par = ns.music_params(A)
n_bg, bg_id = pf.bg_units()
ev = int(bg_id[unit])
nt = min(pair["arr_bg"].shape[-1], int(pair["ntau_freezeout_bg"][ev]) + 1)
arr = pair["arr_bg"][ev][..., :nt]
tab = np.fromfile(eos_path, dtype="<f8").reshape(-1, 4)
eos_e, eos_P, eos_s, eos_T = (np.ascontiguousarray(c) for c in tab.T)
base = {"shear_T_kink": par["kink"], "shear_at_kink": par["at_kink"], "shear_low_T_slope": par["low"],
        "shear_high_T_slope": par["high"], "bulk_max": par["zmax"], "bulk_T_peak": par["Tpeak"],
        "bulk_width": par["width"], "bulk_lambda_asymm": par["lam"]}


def history_fd():
    e = arr[0].astype(np.float64)
    T = np.where(e > 0, np.interp(e, eos_e, eos_T), 0.0)
    P = np.interp(e, eos_e, eos_P)
    fields = np.stack([T, e, P, arr[1], arr[2], arr[3]]).astype(np.float32)
    nx, ny, neta, _ = e.shape
    fd = core.FluidDynamics()
    fd.set_hydro_grid_info(grid["tau_min"], grid["dtau"], nt, grid["x_min"], grid["dx"], nx,
                           grid["y_min"], grid["dy"], ny, grid["eta_min"], grid["deta"], neta, False, False)
    fd.store_fluid_cells_from_numpy_3d(np.ascontiguousarray(fields),
                                       ["temperature", "energy_density", "pressure", "vx", "vy", "vz"])
    fd.set_hydro_status_finished()
    return fd


cells = np.asarray(pf.surface_unit("bg", unit), dtype=np.float32)
fd = history_fd()
res = {}
for gpu in (False, True, True):        # the second GPU run: without the first-use setup
    fd.clearSurfaceCellVector()
    fd.store_surface_from_numpy(cells)
    t0 = time.time()
    used = fd.fill_viscous_from_history(eos_e, eos_P, eos_T, dict(base, gpu=gpu))
    dt = time.time() - t0
    res[gpu] = np.asarray(fd.surface_to_numpy(), dtype=np.float64).reshape(-1, 32)
    print(f"MUSIC cells ({len(cells)}): gpu={gpu} ran_on_gpu={used} {dt:.3f} s")
c64 = cells.astype(np.float64)
u_c = c64[:, [col["u0"], col["u1"], col["u2"], col["u3"]]]
V = np.clip(np.sum(c64[:, [col[f"ds{i}"] for i in range(4)]] * u_c, axis=1), 0, None)
w = V * (np.abs(c64[:, col["eta"]]) < 1)
pc, pg = ns.full(res[False], col), ns.full(res[True], col)
d = pc - pg
print("GPU vs CPU (V-weighted, |eta_s| < 1): rel rms pi %.2e, Pi %.2e; all cells: max |dPi| %.2e, max |dpi| %.2e GeV/fm^3"
      % (np.sqrt(np.sum(w * ns.contract(d, d)) / np.sum(w * ns.contract(pc, pc))),
         np.sqrt(np.sum(w * (res[False][:, col["Pi"]] - res[True][:, col["Pi"]]) ** 2) / np.sum(w * res[False][:, col["Pi"]] ** 2)),
         np.abs(res[False][:, col["Pi"]] - res[True][:, col["Pi"]]).max(), np.abs(d).max()))
pm = ns.full(c64, col)
for name, p in (("CPU", pc), ("GPU", pg)):
    k = np.sum(w * ns.contract(pm, p)) / np.sum(w * ns.contract(p, p))
    print(f"{name} vs MUSIC: shear scale {k:.3f}")

fd2 = history_fd()
fd2.find_freezeout_surface(0.15, grid["dtau"], grid["dx"], grid["deta"])
for gpu in (False, True):
    t0 = time.time()
    used = fd2.fill_viscous_from_history(eos_e, eos_P, eos_T, dict(base, gpu=gpu))
    print(f"history surface: gpu={gpu} ran_on_gpu={used} fill {time.time() - t0:.3f} s")
