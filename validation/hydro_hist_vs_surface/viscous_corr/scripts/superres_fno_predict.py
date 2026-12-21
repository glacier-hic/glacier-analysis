#!/usr/bin/env python
"""Zero-shot FNO super-resolution, step 2a of the super-resolution ceiling (README.md): the
background legs of the grid-check production predicted by a trained FNO from their own first
frame (tau_0 = 0.5), on the training grid or on an integer refinement of it, written as
pair-like files that ``make_surfaces.py --bg-from`` reads in place of the pair file's
arr_bg.

    PYTHONPATH=<glacier-ml-fno>/python python superres_fno_predict.py DATA/*_grid_00??.h5 \\
        --run <runs>/U800_s2 --refine 2,2,2 --out-dir OUT/F3

* Input on the fine grid: the coarse tau_0 frame refined spectrally (make_surfaces.py's
  upsample_leg: DCT-II zero padding in e^(3/4) and the Milne u^x, u^y, tau u^eta), then
  ``FnoPredictor(refine=...)`` (glacierfno >= the zero-shot-superres branch).
* Freeze-out frames as the production writes them: ntau_freezeout_bg = the last frame whose
  largest e is above e(T_sw) + 3 (MUSIC's files end two frames after it), at most the grid's
  tau length; every channel is zero from there on.
* One file per production file, same basename: arr_bg (n_bg, 4, nx, ny, neta, ntau) on the
  (fine) grid, ntau_freezeout_bg, tau_freezeout_bg, the pair file's attributes with the grid
  (nx, ny, neta, x_min, dx, ...) of the prediction, and the prediction's provenance
  (fno_info, fno_refine).  Per background: events/predict_seconds (the FnoPredictor call),
  refine_seconds (the input refinement), gpu_peak_gb (torch's peak allocation).
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))          # make_surfaces.py
import make_surfaces as M  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("pairs", nargs="+", help="the production's pair files (*_grid_00NN.h5)")
    ap.add_argument("--run", required=True, help="the FNO run directory")
    ap.add_argument("--refine", default="1,1,1", help="KX,KY,KETA (default 1,1,1: the training grid)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--bg", default=None, help="background range a:b (default all)")
    ap.add_argument("--T-sw", type=float, default=0.15, dest="T_sw")
    ap.add_argument("--skip-complete", action="store_true")
    a = ap.parse_args()

    import h5py
    import hdf5plugin  # noqa: F401
    import torch
    from glacierfno.inference import FnoPredictor
    from pyglacier.h5_compression import h5_filter_kwargs

    K = tuple(int(v) for v in a.refine.split(","))
    os.makedirs(a.out_dir, exist_ok=True)
    pred = FnoPredictor.from_run(a.run, refine=K if K != (1, 1, 1) else None)
    print(f"model {pred.model_dir}, device {pred.device}, refine {pred.refine}", flush=True)
    kw, label = h5_filter_kwargs("blosc-zstd")

    for src in a.pairs:
        out = os.path.join(a.out_dir, os.path.basename(src))
        if a.skip_complete and os.path.exists(out):
            with h5py.File(out, "r") as f:
                if f.attrs.get("complete", False):
                    print(f"{out} complete, skipped", flush=True)
                    continue
        with h5py.File(src, "r") as fi:
            A = dict(fi.attrs)
            grid = {k: float(A[k]) for k in ("tau_min", "dtau", "x_min", "dx", "y_min", "dy",
                                             "eta_min", "deta")}
            n_bg, _, nx, ny, neta, nt = fi["arr_bg"].shape
            gf, (NX, NY, NE) = M.fine_grid(grid, (nx, ny, neta), K)
            eos = M.Eos(M.eos_table_of(A))
            e_sw = float(eos.e_of_T(a.T_sw))
            bgs = M.event_range(a.bg, n_bg)
            tmp = out + ".part"
            with h5py.File(tmp, "w") as fo:
                for k, v in A.items():
                    fo.attrs[k] = v
                for k in ("x_min", "dx", "y_min", "dy", "eta_min", "deta"):
                    fo.attrs[k] = gf[k]
                fo.attrs["nx"], fo.attrs["ny"], fo.attrs["neta"] = NX, NY, NE
                fo.attrs["complete"] = False
                fo.attrs["fno_source_pair"] = os.path.abspath(src)
                fo.attrs["fno_refine"] = list(K)
                fo.attrs["fno_info"] = json.dumps(pred.info, default=str)
                fo.attrs["fno_freezeout_rule"] = (
                    f"ntau_freezeout_bg = last frame with max e > e(T_sw={a.T_sw}) = {e_sw:.5f}"
                    " GeV/fm^3, + 3, at most ntau; zero from there on")
                ds = fo.create_dataset("arr_bg", (n_bg, 4, NX, NY, NE, nt), dtype=np.float32,
                                       chunks=(1, 4, NX, NY, NE, 1), **kw)
                for k, v in fi["arr_bg"].attrs.items():
                    ds.attrs[k] = v
                ds.attrs["compression"] = label
                nfo = np.zeros(n_bg, np.int32)
                rows = {k: np.full(n_bg, np.nan) for k in
                        ("predict_seconds", "refine_seconds", "gpu_peak_gb", "write_seconds")}
                for b in bgs:
                    ic = fi["arr_bg"][b, ..., 0]
                    t0 = time.time()
                    if K != (1, 1, 1):
                        ic = M.upsample_leg(ic[..., None], grid, K, "spectral")[..., 0]
                    t1 = time.time()
                    if pred.device.type == "cuda":
                        torch.cuda.init(); torch.cuda.reset_peak_memory_stats()
                    evo = pred.predict(ic, grid=gf, n_tau=nt, batch_size=1)[0]
                    t2 = time.time()
                    m = evo[0].reshape(-1, nt).max(axis=0)
                    above = np.nonzero(m > e_sw)[0]
                    n = min(nt, int(above.max()) + 3 if len(above) else 1)
                    evo[..., n:] = 0.0
                    nfo[b] = n
                    for it in range(n):              # frames past n stay unallocated (zero)
                        ds[b, ..., it] = evo[..., it]
                    t3 = time.time()
                    rows["refine_seconds"][b] = t1 - t0
                    rows["predict_seconds"][b] = t2 - t1
                    rows["write_seconds"][b] = t3 - t2
                    if pred.device.type == "cuda":
                        rows["gpu_peak_gb"][b] = torch.cuda.max_memory_allocated() / 1e9
                    print(f"  {os.path.basename(src)} bg {b}: refine {t1 - t0:.1f} s, predict "
                          f"{t2 - t1:.1f} s, peak {rows['gpu_peak_gb'][b]:.1f} GB, write "
                          f"{t3 - t2:.1f} s, ntau_freezeout {n} (MUSIC "
                          f"{int(fi['ntau_freezeout_bg'][b])})", flush=True)
                    del evo
                fo.create_dataset("ntau_freezeout_bg", data=nfo)
                fo.create_dataset("tau_freezeout_bg",
                                  data=(grid["tau_min"] + grid["dtau"] * (nfo - 1)).astype(np.float32))
                fo.create_dataset("ntau_freezeout_bg_music", data=fi["ntau_freezeout_bg"][:])
                g = fo.create_group("events")
                for k, v in rows.items():
                    g.create_dataset(k, data=v)
                fo.attrs["complete"] = True
            os.replace(tmp, out)
        print(f"{out}: {os.path.getsize(out) / 1e9:.2f} GB", flush=True)


if __name__ == "__main__":
    main()
