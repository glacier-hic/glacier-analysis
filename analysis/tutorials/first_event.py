#!/usr/bin/env python3
"""A first look at the event of js-contrib's first-event example (pythonic/oo_workflow.py):
the event record, dN_ch/deta and <pT> of the medium's hadrons, and the jets of the jet's
hadrons.

    python analysis/tutorials/first_event.py OUT_DIR [--name oo_workflow] [--R 0.4]

OUT_DIR holds <name>_hadrons_bulk_bg.h5 (the medium: iSS on the freeze-out surface, one sample
per oversample) and <name>_hadrons_jet_frag.h5 (the jet's hadrons), as oo_workflow.py writes
them.  The script uses js-contrib's readers (jetscape.HadronArray, jetscape.select) and its jet
finder (jetscape.jets.antikt): a starting point for an analysis of your own (the website's
"Writing an analysis").  No GPU and no X-SCAPE needed: any setup with the jetscape package.
"""
import argparse
import os
import sys

import awkward as ak
import jetscape as js
import numpy as np
from jetscape import jets as J


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out_dir", help="the directory oo_workflow.py wrote (its --outdir)")
    ap.add_argument("--name", default="oo_workflow", help="the file stem (default oo_workflow)")
    ap.add_argument("--R", type=float, default=0.4, help="anti-kT radius (default 0.4)")
    a = ap.parse_args(argv)

    path = {tag: os.path.join(a.out_dir, f"{a.name}_hadrons_{tag}.h5")
            for tag in ("bulk_bg", "jet_frag")}
    missing = [p for p in path.values() if not os.path.isfile(p)]
    if missing:
        sys.exit("first_event.py: not found: " + ", ".join(missing)
                 + " (run oo_workflow.py with --outdir OUT_DIR first)")

    bulk = js.HadronArray.from_h5(path["bulk_bg"])      # the medium's hadrons
    jet = js.HadronArray.from_h5(path["jet_frag"])      # the jet's hadrons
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
    print(f"medium: dN_ch/deta at |eta| < 0.5 = {ak.mean(ak.num(mid, axis=2)):.1f} "
          f"(mean over {bulk.n_samples} oversamples; they share one fluid)")
    print(f"medium: <pT> of those = {ak.mean(mid.pt):.3f} GeV")

    # the jet's hadrons: anti-kT jets per sample (one sample per event here)
    ev = np.repeat(np.arange(jet.n_samples), np.asarray(jet.sample_counts))
    je, jpt, jeta, _ = J.antikt(jet.p, ev, jet.n_samples, a.R, ptmin=5.0)
    for s in range(jet.n_samples):
        pts = np.sort(jpt[je == s])[::-1]
        if len(pts):
            print(f"jet hadrons, sample {s}: {len(pts)} anti-kT R={a.R} jets above 5 GeV, "
                  f"leading pT {pts[0]:.1f} GeV at eta {float(jeta[je == s][np.argmax(jpt[je == s])]):.2f}")
        else:
            print(f"jet hadrons, sample {s}: no anti-kT R={a.R} jet above 5 GeV")
    return 0


if __name__ == "__main__":
    sys.exit(main())
