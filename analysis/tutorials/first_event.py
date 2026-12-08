#!/usr/bin/env python3
"""A first look at the event of js-contrib's first-event example (one central Au+Au event at
200 GeV from prod_AuAu_0_10_jet/run_prod_jet_single.py): the event record, dN_ch/deta and <pT>
of the medium's hadrons, and the jets of the jet's hadrons with the medium's holes subtracted.

    python analysis/tutorials/first_event.py OUT_DIR [--name STEM] [--R 0.4]

OUT_DIR holds <stem>_hadrons_bulk_bg.h5 (the medium: iSS on the freeze-out surface, one sample
per oversample) and <stem>_hadrons_jet_frag.h5 (the jet's hadrons; with recoils, the holes'
hadrons have pstat < 0), as the one-stage driver and pythonic/oo_workflow.py write them.  Without
--name the stem is found in OUT_DIR when it holds one jet file.  The script uses js-contrib's
readers (pyglacier.HadronArray, pyglacier.select) and the jet tools of analysis/common/jets.py
(antikt, subtract_negatives): a starting point for an analysis of your own (the website's
"Writing an analysis").  No GPU and no X-SCAPE needed: any setup with the jetscape package.
"""
import argparse
import glob
import os
import sys

import awkward as ak
import pyglacier as js
import numpy as np

# js-analysis's jet prescriptions (analysis/common/jets.py: anti-kT from the jetscape package,
# JETSCAPE's hole subtraction): they left the package with GLACIER, and this file works with both
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from common import jets as J  # noqa: E402


def find_stem(out_dir, name):
    if name:
        return name
    found = sorted(glob.glob(os.path.join(out_dir, "*_hadrons_jet_frag.h5")))
    if len(found) != 1:
        sys.exit(f"first_event.py: {len(found)} *_hadrons_jet_frag.h5 files in {out_dir}; "
                 "give the file stem with --name"
                 + ("" if found else " (or run the first-event example with --outdir OUT_DIR first)"))
    return os.path.basename(found[0])[:-len("_hadrons_jet_frag.h5")]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out_dir", help="the directory the example wrote (its --outdir)")
    ap.add_argument("--name", help="the file stem (default: the one jet file in OUT_DIR)")
    ap.add_argument("--R", type=float, default=0.4, help="anti-kT radius (default 0.4)")
    a = ap.parse_args(argv)

    stem = find_stem(a.out_dir, a.name)
    path = {tag: os.path.join(a.out_dir, f"{stem}_hadrons_{tag}.h5")
            for tag in ("bulk_bg", "jet_frag")}
    missing = [p for p in path.values() if not os.path.isfile(p)]
    if missing:
        sys.exit("first_event.py: not found: " + ", ".join(missing))

    bulk = js.HadronArray.from_h5(path["bulk_bg"])      # the medium's hadrons
    jet = js.HadronArray.from_h5(path["jet_frag"])      # the jet's hadrons (and the holes')
    print(bulk, "|", jet)

    # the event record, one entry per event (unit)
    u = jet.info["units"]
    fields = [("pthat", "pT-hat {:.1f} GeV"), ("glauber_b", "b {:.2f} fm"),
              ("glauber_npart", "N_part {:.0f}"), ("glauber_ncoll", "N_coll {:.0f}")]
    for i in range(len(u["event"])):
        record = [fmt.format(float(u[k][i])) for k, fmt in fields if k in u]
        print(f"event {int(u['event'][i])}: " + ", ".join(record))

    # the medium: charged hadrons at mid-rapidity, averaged over the oversamples
    b = bulk.to_awkward(by_unit=True)                   # events x oversamples x hadrons
    ch = b[js.select(b, "charged")]
    mid = ch[abs(ch.eta) < 0.5]
    over = (f"mean over {bulk.n_samples} oversamples; they share one fluid"
            if bulk.n_samples > 1 else "one sample")
    print(f"medium: dN_ch/deta at |eta| < 0.5 = {ak.mean(ak.num(mid, axis=2)):.1f} ({over})")
    print(f"medium: <pT> of those = {ak.mean(mid.pt):.3f} GeV")

    # the jet's hadrons: anti-kT jets of the positive hadrons per sample, then the holes'
    # hadrons (pstat < 0) inside the cone subtracted from each jet's pT (JETSCAPE's recipe)
    ev = np.repeat(np.arange(jet.n_samples), np.asarray(jet.sample_counts))
    pos, neg = jet.pstat >= 0, jet.pstat < 0
    je, jpt, jeta, jphi, jx, jy = J.antikt(jet.p[pos], ev[pos], jet.n_samples, a.R,
                                            ptmin=5.0, full=True)
    holes = np.column_stack([ev[neg], jet.p[neg]])
    jsub = J.subtract_negatives(je, jeta, jphi, jx, jy, holes, a.R)
    for s in range(jet.n_samples):
        nh = int(np.count_nonzero(ev[neg] == s))
        k = np.flatnonzero(je == s)
        if not len(k):
            print(f"jet hadrons, sample {s}: no anti-kT R={a.R} jet above 5 GeV")
            continue
        lead = k[np.argmax(jsub[k])]
        holes_txt = (f", {jsub[lead]:.1f} GeV after subtracting the holes' hadrons "
                     f"({nh} in the event)" if nh else "")
        print(f"jet hadrons, sample {s}: {len(k)} anti-kT R={a.R} jets above 5 GeV, leading "
              f"pT {jpt[lead]:.1f} GeV{holes_txt} at eta {jeta[lead]:.2f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
