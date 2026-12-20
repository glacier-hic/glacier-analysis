#!/usr/bin/env python
"""MUSIC vs FNO, both run from the strings: the bulk hadrons of run_prod_jet_single.py (MUSIC,
its own freeze-out surface with pi, Pi) and of run_fno_live.py (the FNO's evolution, the
viscous terms rebuilt with --viscous), jobs with the same seeds, so the same collisions and
hard scatterings.  Writes a summary in analyze.py's format (had/<route>/bg/<observable>, one
row per event, paired across the routes) plus the jet hadrons' charged pT spectrum and the
per-event times the files record.

    python fno_vs_music.py MUSIC_DIR FNO_DIR --out summary_fno_vs_music.npz
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))          # hydro_hist_vs_surface/analyze.py
import analyze as A  # noqa: E402

JET_PT_EDGES = np.array([1, 2, 3, 4, 6, 8, 10, 14, 20, 30, 40])


def seed_of(path):
    return int(re.search(r"seed0*(\d+)_hadrons", os.path.basename(path)).group(1))


def files(d, tag):
    return {seed_of(p): p for p in glob.glob(os.path.join(d, f"*_hadrons_{tag}.h5"))}


def jet_spectrum(h, u):
    from pyglacier.hadrons_h5 import EventHadrons
    ev = EventHadrons(h, u)
    ns = max(ev.n_samples, 1)
    sel = ev.charged & (np.abs(ev.eta) < 1)
    return np.histogram(ev.pt[sel], JET_PT_EDGES)[0] / ns / np.diff(JET_PT_EDGES)


def unit_times(path):
    import h5py
    with h5py.File(path, "r") as f:
        u = f["units"]
        return {k: u[k][...] for k in u.keys() if k.startswith("seconds_")}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("music"); ap.add_argument("fno")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    from pyglacier.hadrons_h5 import Hadrons
    routes = {"music": a.music, "fno": a.fno}
    bg = {r: files(d, "bulk_bg") for r, d in routes.items()}
    jet = {r: files(d, "jet_frag") for r, d in routes.items()}
    seeds = sorted(set(bg["music"]) & set(bg["fno"]))
    if not seeds:
        sys.exit("no seed in both directories")
    res, meta = {}, {"seeds": seeds, "routes": routes, "events": {}}
    pthat = {}
    for r in routes:
        rows, jrows, pth, times = [], [], [], {}
        for s in seeds:
            h = Hadrons.from_h5(bg[r][s], decay_to="base")
            n = h.n_units if hasattr(h, "n_units") else len(np.unique(h.unit))
            for e in range(n):
                rows.append(A.unit_observables(h, h.unit_index(e), np.nan, np.nan))
            del h
            hj = Hadrons.from_h5(jet[r][s], decay_to="base")
            import h5py
            with h5py.File(jet[r][s], "r") as f:
                pth.append(f["units/pthat"][...])
            for e in range(len(pth[-1])):
                jrows.append(jet_spectrum(hj, hj.unit_index(e)))
            del hj
            for k, v in unit_times(bg[r][s]).items():
                times.setdefault(k, []).append(v)
        for k in rows[0]:
            res[f"had/{r}/bg/{k}"] = np.stack([np.asarray(x[k]) for x in rows])
        res[f"jet/{r}/ptspec_ch"] = np.stack(jrows)
        for k, v in times.items():
            res[f"time/{r}/{k}"] = np.concatenate(v)
        pthat[r] = np.concatenate(pth)
        meta["events"][r] = len(rows)
        print(f"{r}: {len(rows)} events", flush=True)
    if not np.array_equal(pthat["music"], pthat["fno"]):
        print("WARNING: the routes' pTHat differ event by event: not the same collisions",
              file=sys.stderr)
    meta["same_pthat"] = bool(np.array_equal(pthat["music"], pthat["fno"]))
    res["jet/pthat"] = pthat["music"]
    for k, v in (("ETA_EDGES", A.ETA_EDGES), ("PT_EDGES", A.PT_EDGES), ("PTV_EDGES", A.PTV_EDGES),
                 ("PTCH_EDGES", A.PTCH_EDGES), ("JET_PT_EDGES", JET_PT_EDGES)):
        res[f"edges/{k}"] = v
    res["meta"] = np.array(json.dumps(meta))
    np.savez_compressed(a.out, **res)
    print("->", a.out)


if __name__ == "__main__":
    main()
