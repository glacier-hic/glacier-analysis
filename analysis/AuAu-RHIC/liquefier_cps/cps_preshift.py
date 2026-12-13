#!/usr/bin/env python3
"""cps_preshift.py -- copies of jet_frag files with Colorless's close-pair shift already applied to partons/, at
a chosen value, for a value scan without changing X-SCAPE.

ColorlessHadronization.cc's shift (pairs with |delta p| < f Lambda_QCD: the parton with the larger |pz| gets
+-f Lambda_QCD in pz, one pass over the pairs in stored order with stale momenta, positive partons and holes
separately) is replayed here with liq_cps_compare.cps_replay at f = FACTOR (Lambda_QCD = 0.2 GeV, the C++
default f = 4). The copies are then re-hadronized with the shift off (<close_pair_shift>0):

    python cps_preshift.py --factor 2 --out DIR IN_hadrons_jet_frag.h5 [...]
    python rehadronize_colorless.py DIR/<name> --out OUT/<name> --hadronize-xml hadronize_noshift.xml ...

The copies keep the source's file name, so rehadronize_colorless.py seeds them as it seeds the source. One
difference from the C++: Colorless builds its colour chains (nearest Delta R) before the shift, the copies'
chains are built from the shifted momenta; f = 4 against the in-job shift measures that. Model, not vetted.
"""
from __future__ import annotations

import argparse
import os
import shutil
import sys
from pathlib import Path

import h5py
import hdf5plugin  # noqa: F401
import numpy as np

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from liq_cps_compare import cps_replay  # noqa: E402

LAMBDA_QCD = 0.2


def preshift(src, dst, factor):
    shutil.copyfile(src, dst)
    fires = [0, 0]
    with h5py.File(dst, "r+") as h:
        g = h["partons"]
        cols = {c: i for i, c in enumerate(g.attrs["columns"])}
        d = g["data"][:]
        o = g["offsets"][:]
        ic = [cols[c] for c in ("E", "px", "py", "pz")]
        st = d[:, cols["pstat"]].astype(int)
        sh = d[:, cols["shower"]]
        for e in range(len(o) - 1):
            a, b = o[e], o[e + 1]
            if np.any(np.diff(sh[a:b]) < 0):
                raise SystemExit(f"{src}: event {e} not in shower order")
            for k, sel in enumerate((np.isin(st[a:b], (0, 1, 22)), st[a:b] == -1)):
                rows = a + np.flatnonzero(sel)
                if len(rows) < 2:
                    continue
                p = d[np.ix_(rows, ic)].copy()
                n, _ = cps_replay(p, factor * LAMBDA_QCD)
                fires[k] += n
                d[np.ix_(rows, ic)] = p
        g["data"][...] = d
        h.attrs["cps_preshift_factor"] = float(factor)
        h.attrs["cps_preshift_source"] = str(src)
    return fires


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("files", nargs="+")
    ap.add_argument("--factor", type=float, required=True, help="the shift in units of Lambda_QCD = 0.2 GeV (C++: 4)")
    ap.add_argument("--out", required=True, help="output directory (must not be the source's)")
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for f in a.files:
        dst = out / Path(f).name
        if dst.resolve() == Path(f).resolve():
            raise SystemExit("--out is the source directory")
        fires = preshift(f, dst, a.factor)
        print(f"{Path(f).name}: f = {a.factor:g} ({a.factor * LAMBDA_QCD:.2f} GeV), firings {fires[0]} (positive), "
              f"{fires[1]} (holes) -> {dst}", flush=True)


if __name__ == "__main__":
    main()
