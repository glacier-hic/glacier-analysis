"""The lab eta density of every hydro background alone (bulk_bg; charged, 1-2 and 2-4 GeV, |eta| <
2.4, per oversample): dijet_deta.py's density for mixed events of the bulk.

    python bulk_lab.py OUT.npz TRACKS.npz... [-j PROCESSES]      # the files' track files (jetfile.py --tracks)
"""
import argparse
from multiprocessing import Pool

import numpy as np

from dijet_map import Tracks, binned, lab


def one(path):
    t = Tracks(path)
    return t.stem, np.array([np.mean([lab(x) for x in binned(t.unit("bulk_bg", u))], 0) for u in sorted(t.row["bulk_bg"])])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("tracks", nargs="+", help="the track files of the Pb+Pb jobs")
    ap.add_argument("-j", type=int, default=8)
    a = ap.parse_args()
    with Pool(a.j) as pool:
        r = pool.map(one, sorted(a.tracks), chunksize=4)
    np.savez(a.out, stem=[s for s, _ in r], lab=np.array([x for _, x in r]))
    print(f"{len(r)} files, {sum(len(x) for _, x in r)} backgrounds -> {a.out}")
