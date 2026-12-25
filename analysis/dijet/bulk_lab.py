"""The lab eta density of every hydro background alone (bulk_bg; charged, 1-2 and 2-4 GeV, |eta| <
2.4, per oversample): dijet_deta.py's density for mixed events of the bulk.

    python bulk_lab.py OUT.npz STEM... [-j PROCESSES]
"""
import argparse
import os
from multiprocessing import Pool

import numpy as np

from dijet_map import Hadrons, lab, tracks


def one(stem):
    B, J = (Hadrons(f"{stem}_hadrons_{t}.h5") for t in ("bulk_bg", "bulk_jet"))
    out = []
    for u in np.unique(J.f["units"]["bg_unit"][:]):
        p, i, o = B.unit(int(u))
        out.append(lab(tracks(p, i)) / (len(o) - 1))
    return os.path.basename(stem), np.array(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("stem", nargs="+", help="the files' paths without _hadrons_*.h5")
    ap.add_argument("-j", type=int, default=8)
    a = ap.parse_args()
    with Pool(a.j) as pool:
        r = pool.map(one, sorted(a.stem), chunksize=4)
    np.savez(a.out, stem=[s for s, _ in r], lab=np.array([x for _, x in r]))
    print(f"{len(r)} files, {sum(len(x) for _, x in r)} backgrounds -> {a.out}")
