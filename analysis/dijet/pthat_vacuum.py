#!/usr/bin/env python3
"""Vacuum PYTHIA 8 dijets at 5.02 TeV for the pTHat window layout of CMS HIN-25-012 (window_layout_dijet.py;
README_pthat.md).  One npz per pTHat window: per event pTHat, the two hard-process partons' y, the two hardest
partons of status 62 (pT, y: after ISR and MPI, what X-SCAPE's PythiaGun hands to the framework and cuts on with
<partonYMax>) and the 4 hardest anti-kT R = 0.4 jets (pT, eta, phi) of all visible final particles, |eta| < 3;
the window's cross section (pb).

    python pthat_vacuum.py                    # the default windows, all at once -> runs/dijet_pthat/data/vacuum_nofsr
    python pthat_vacuum.py --fsr on --out ../runs/dijet_pthat/data/vacuum_fsr
    python pthat_vacuum.py --windows 80-90,90-100 --events 30000 --seed 141

HardQCD:all, PYTHIA's default tune (Monash), ISR and MPI on as in the production XMLs (PbPb_0_*_jet.xml).  FSR is
off by default: in the production MATTER showers the partons PythiaGun hands over (<FSR_on>0</FSR_on>).  The
jets then come from unshowered partons + ISR + MPI, hadronized: a stand-in for MATTER's vacuum shower.
~200 events/s per process with the jet finding; the default set (234k events) takes ~3 min on 15 cores."""
import argparse
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))                        # jetcorr
from jetcorr import runs  # noqa: E402

#: window -> events (the low windows get more: few of their events pass jet1 > 130 GeV)
DEFAULT = {"60-80": 30000, "80-90": 30000, "90-100": 30000, "100-110": 12000, "110-120": 12000,
           "120-130": 12000, "130-140": 12000, "140-160": 12000, "160-180": 12000, "180-200": 12000,
           "200-230": 12000, "230-260": 12000, "260-300": 12000, "300-400": 12000, "400-600": 12000}


def one(lo, hi, nev, seed, out, fsr):
    import fastjet as fj
    import pythia8
    p = pythia8.Pythia("", False)
    for s in ["Beams:eCM = 5020", "HardQCD:all = on", f"PhaseSpace:pTHatMin = {lo}",
              f"PhaseSpace:pTHatMax = {hi}", "Random:setSeed = on", f"Random:seed = {seed}",
              "Next:numberCount = 0", "Print:quiet = on", f"PartonLevel:FSR = {fsr}"]:
        p.readString(s)
    p.init()
    jd = fj.JetDefinition(fj.antikt_algorithm, 0.4)
    pth = np.zeros(nev)
    party = np.zeros((nev, 2))
    p62 = np.zeros((nev, 2, 2))
    jets = np.zeros((nev, 4, 3))
    i = 0
    while i < nev:
        if not p.next():
            continue
        ev = p.event
        party[i] = (p.process[5].y(), p.process[6].y())
        pth[i] = p.infoPython().pTHat()
        cand = sorted([(ev[k].pT(), ev[k].y()) for k in range(ev.size())
                       if abs(ev[k].status()) == 62 and (ev[k].isGluon() or abs(ev[k].id()) < 6)],
                      reverse=True)[:2]
        for m, c in enumerate(cand):
            p62[i, m] = c
        parts = [fj.PseudoJet(q.px(), q.py(), q.pz(), q.e()) for q in (ev[k] for k in range(ev.size()))
                 if q.isFinal() and q.isVisible() and abs(q.eta()) < 3.0]
        for m, j in enumerate(fj.sorted_by_pt(jd(parts))[:4] if parts else []):
            jets[i, m] = (j.pt(), j.eta(), j.phi())
        i += 1
    sig = p.infoPython().sigmaGen() * 1e9                       # mb -> pb
    np.savez(out, pthat=pth, party=party, p62=p62, jets=jets, sigma=sig, lo=lo, hi=hi, fsr=fsr)
    print(f"{lo:g}-{hi:g}: {nev} events, sigma {sig:.4g} pb -> {out}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--windows", help="comma-separated lo-hi (default: the 15 windows 60-80 ... 400-600)")
    ap.add_argument("--events", type=int, help="events per window (default: 30k below 100 GeV, 12k above)")
    ap.add_argument("--seed", type=int, default=41, help="seed of the first window; +1 per window (default 41)")
    ap.add_argument("--fsr", choices=("on", "off"), default="off")
    ap.add_argument("--out", help="output directory (default runs/dijet_pthat/data/vacuum_nofsr or _fsr)")
    ap.add_argument("--one", nargs=4, metavar=("LO", "HI", "N", "SEED"), help=argparse.SUPPRESS)
    a = ap.parse_args()
    out = a.out or runs.data("dijet_pthat", "vacuum_nofsr" if a.fsr == "off" else "vacuum_fsr")
    if a.one:
        lo, hi, n, seed = float(a.one[0]), float(a.one[1]), int(a.one[2]), int(a.one[3])
        one(lo, hi, n, seed, os.path.join(out, f"w_{a.one[0]}-{a.one[1]}.npz"), a.fsr)
        return
    wins = a.windows.split(",") if a.windows else list(DEFAULT)
    os.makedirs(out, exist_ok=True)
    procs = []
    for k, w in enumerate(wins):                                  # one process per window
        lo, hi = w.split("-")
        n = a.events or DEFAULT.get(w, 12000)
        procs.append(subprocess.Popen([sys.executable, __file__, "--fsr", a.fsr, "--out", out,
                                       "--one", lo, hi, str(n), str(a.seed + k)]))
    sys.exit(max(p.wait() for p in procs))


if __name__ == "__main__":
    main()
