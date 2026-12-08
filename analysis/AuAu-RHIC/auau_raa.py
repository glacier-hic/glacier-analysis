#!/usr/bin/env python3
"""
analysis/AuAu-RHIC/auau_raa.py -- R_AA of central Au+Au 200 GeV (0-10 %) for the one-stage validation:
the Au+Au jobs of run_validation.sh (run 1) against the PP19 p+p reference, in the observables of STAR and
PHENIX.  Model results, not vetted.

    python auau_raa.py -j 12                                  # $AUAU_RUN1, $PP19_ROOT -> results/auau_raa_run1.json
    python auau_raa.py --auau-glob 'DIR/*/*_hadrons_jet_frag.h5' --pp-glob 'P/*/*_hadrons_jet_frag.h5' --tag t
    python auau_raa.py --min-entries 5                        # the stitching rule (below) -> ..._min5.json
    python auau_raa.py --medium 2d -j 12                      # $AUAU_RUN1_2D, $PP19_ROOT -> results/auau_raa_run1_2d.json

Inputs: the jet_frag files of finished jobs (a job's .json is written at its end).  Au+Au: run 1 of
run_validation.sh (prod_AuAu_0_10_jet/run_prod_jet_single.py: 0-10 % by b < 4.7 fm, hard partons |y| < 1
"any", applied in the jobs), default the files in $AUAU_RUN1 or one level below it ($AUAU_RUN1/*/*_hadrons_jet_frag.h5).  p+p: PP19
(prod_AuAu_0_10_jet/run_prod_vacuum.py with config/pp19_200.xml), default the files in $PP19_ROOT or one level below it;
the same |y| < 1 "any" cut is applied here through the stored hardest partons' rapidities
(parton_y_lead / parton_y_sub).  One hard scattering per Au+Au event, so
R_AA(pT) = sum_AA w dN/dpT / sum_pp w dN/dpT with w = sigma_window / N_window (oo_analysis_rhic's
stitch_pieces); errors from the summed squared weights.

Observables (hard event only, i.e. the jet_frag hadrons; no bulk, so no background subtraction):
- pions (pi+ + pi-)/2, |eta| < 0.35, PHENIX's pi0 bins (the pi0 are decayed in these files);
- charged hadrons, |eta| < 1;
- STAR's acceptances: pi+- |y| < 0.5 (pion_star, 1110.0579's bins) and (h+ + h-)/2 |eta| < 0.5 (had_star);
- charged jets anti-kT R = 0.2, 0.3, 0.4, constituents pT > 0.2 GeV, |eta_jet| < 1 - R, STAR's bins; with
  and without STAR's leading-charged-track cut pT,lead > 5 GeV (a charged hadron above 5 GeV within
  dR < R of the jet axis). STAR's R_AA^Pythia puts the cut on the Au+Au jets only (its PYTHIA reference
  has none): key chjet_R*_star = Au+Au with the cut / p+p without; chjet_R*_lead5 has the cut in both;
- full jets anti-kT R = 0.4, |eta_jet| < 0.5 (2204.01163 Fig. 15's prediction).
The medium's holes: Colorless hadronizes them in a negative pass (hadrons with pstat -1), subtracted at
hadron level as JETSCAPE does (2204.01163 eq. 28): spectra positive - negative, jets of the positive
hadrons minus the negative hadrons in the cone (charged ones for charged jets, visible ones for full jets).
A medium file without negative hadrons stops the script: the parton-level subtraction belongs to the
other chain.  Every jet
spectrum also without the subtraction (key suffix _raw), to show its size.  A file without negative
hadrons (the p+p vacuum) has nothing to subtract.
Also the bulk (iSS) at mid-rapidity, 0-10 %, when the jobs wrote it: charged dN/deta |eta| < 0.5 and
<pT> of pi, K, p.
Errors: "err" per error group (the events sharing a reused hydro event are one group: unit // reuse),
"err_event" per event; equal without hydro reuse.  Only the plain-Glauber chain (prod_AuAu_0_10_jet's
drivers: PythiaGun, no initial-state shower module, no hard-momentum subtraction) is analysed here.
Stitching rule (optional, --min-entries N; off by default, then every window enters every bin): a window
enters a bin only where the p+p reference has at least N events with entries there (--min-entries-on
both: Au+Au and p+p), the same windows in numerator and denominator.  Counting the Au+Au entries biases
R_AA upward (a strongly suppressed window has few Au+Au entries because of the suppression itself),
hence p+p by default.  Reported per bin: the share of each sample's yield left out (dropped_share_auau/_pp,
flag_dropped above DROP_FLAG) and R_AA without the rule (raa_norule).  Per bin also the effective number
of events n_eff = (sum w)^2 / sum w^2 (neff_auau, neff_pp): where it is small (below ~20), a few events
from the low windows carry the bin and its error is unreliable.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import _auau_paths as P  # noqa: E402  (this directory and analysis/OO-RHIC on sys.path)
ROOT = P.ROOT                                # analysis/AuAu-RHIC: results/
sys.path.insert(0, str(HERE.parent))         # analysis: common
from common import decay as D  # noqa: E402            (the decay level, reading)
from common import inputs as I  # noqa: E402           (finished files, the recorded glob)
from common import stitch_rule as R  # noqa: E402      (the stitching rule, spectra)
from common.defaults import CONST_PTMIN, DROP_FLAG, INVISIBLE  # noqa: E402
import pyglacier.hadrons_h5 as H  # noqa: E402          (charged species, oversample layout)
from common import jets as J  # noqa: E402                (anti-kT, the hole subtraction, leading track)
from pyglacier import kinematics as K, stitching as S  # noqa: E402

#: the default inputs: run 1 and PP19 as run_validation.sh writes them (OUT/run1/<part>, OUT/pp19/<part>)
AUAU_RUN1 = os.environ.get("AUAU_RUN1", "")
#: the same three parts on the 2+1D medium (run_validation.sh --medium 2d: OUT/run1_2d/<part>)
AUAU_RUN1_2D = os.environ.get("AUAU_RUN1_2D", "")
PP19_ROOT = os.environ.get("PP19_ROOT", "")
#: the two layouts of a root: the files one level below it (run_validation.sh's OUT/run1/{a,b,c}) or
#: directly in it (the flat folders on the OSDF)
LAYOUTS = ("*/*_hadrons_jet_frag.h5", "*_hadrons_jet_frag.h5")
GLOB = LAYOUTS[0]


symbolic = I.symbolic


def from_root(root):
    """The finished jet_frag files below an environment root, in either layout -> (files, the layouts that
    found them, joined by ' + ')."""
    fs, used = [], []
    for lay in LAYOUTS:
        got = files(os.path.join(root, lay))
        if got:
            fs += got
            used.append(lay)
    return fs, " + ".join(used) or LAYOUTS[0]
PI_EDGES = np.array([5, 5.5, 6, 6.5, 7, 7.5, 8, 8.5, 9, 9.5, 10, 12, 14, 16, 18, 20.0])
HAD_EDGES = np.array([5, 6, 7, 8, 10, 12, 15, 20, 25.0])
STAR_PI_EDGES = np.array([5, 5.5, 6, 6.5, 7, 8, 10, 12, 15.0])      # STAR pi+- R_AA (1110.0579) bins from 5 GeV
STAR_H_EDGES = np.array([5.1, 6, 7, 8, 9, 10, 12, 15.0])            # STAR h+- R_AA (nucl-ex/0305015) bins to 10 GeV, extended
CHJ_EDGES = np.array([8, 10, 12, 14, 16, 20, 25, 30.0])
FJ_EDGES = np.array([10, 15, 20, 25, 30, 35, 40, 50.0])
YMAX = 1.0
LEAD = 5.0


finished = I.finished
files = I.files


def lead_ok(je, jeta, jphi, ev_c, pt_c, eta_c, phi_c, R):
    """A charged hadron above LEAD GeV within dR < R of each jet axis (pyglacier.jets.has_leading_track)."""
    return J.has_leading_track(je, jeta, jphi, ev_c, pt_c, eta_c, phi_c, R, LEAD)


def one_file(path):
    import h5py
    import hdf5plugin  # noqa: F401
    bf = path.replace("_jet_frag.h5", "_bulk_bg.h5")
    with h5py.File(path) as h:
        n = int(h.attrs["nunits_written"])
        sig = np.asarray(h.attrs["pthat_bin_sigma_gen"], float)
        nacc = np.asarray(h.attrs["pthat_bin_n_accepted"], float)
        bins = [tuple(map(float, w)) for w in np.asarray(h.attrs["pthat_bins"]).reshape(-1, 2)]
        win = h["units/pthat_bin"][:n].astype(int)
        pthat = h["units/pthat"][:n].astype(float)
        yl, ys = h["units/parton_y_lead"][:n], h["units/parton_y_sub"][:n]
        ycut = "parton_ymax" in h.attrs
        # the medium's holes: hole partons (pstat -1) in partons/ (rehadronized files carry no "vacuum"
        # attribute, so the partons decide)
        if "partons/data" in h:
            hole_partons = bool((h["partons/data"][:, 2] == -1).any())
        else:
            hole_partons = not bool(h.attrs.get("vacuum", False))
        r = D.read_hadrons(h, n)                        # at the decay level of --decay-to (D.DECAY_TO)
        pa, ca, pid, pst = r["p"], r["counts"], r["pid"], r["pstat"]
        so, uo = r["sample_offsets"], r["unit_offsets"]
        # the medium an event's jet ran in: with hydro reuse (run_prod_jet_single.py --reuse, attribute
        # reuse) events share a medium, so they are one error group
        if int(h.attrs.get("reuse", 1)) > 1:
            grp = np.arange(n) // int(h.attrs["reuse"])
        else:
            grp = np.arange(n)
    # the |y| < 1 "any" cut: already applied in the Au+Au jobs; applied here to p+p
    keep = np.ones(n, bool) if ycut else (np.abs(yl) < YMAX) | (np.abs(ys) < YMAX)
    # fragmentation oversamples (--n-frag): every sample is hadronized from the same partons, so each is
    # analysed as a sub-event (jets clustered per sample) and the samples of an event are averaged with weight 1/N_samples into the event's row: the
    # errors stay per event (AGENTS.md rule 4).  One sample per event: ns = n, identical to before.
    # Samples without any hadron (Pythia could not hadronize them with any seed) are left out of the
    # average (oo_analysis_rhic.samples_to_units).
    nsu = np.diff(uo).astype(int)                       # samples per unit
    ns = int(uo[n])                                     # samples in the file (first n units)
    unit_of = np.repeat(np.arange(n), nsu)              # unit of each sample
    ca = np.diff(so[: ns + 1]).astype(int)              # particles per sample
    n_units, n = n, ns                                  # below, "events" are samples
    ev = np.repeat(np.arange(n), ca)
    pt, eta, phi = K.pt_eta_phi(pa)
    ch = np.isin(np.abs(pid), H.CHARGED_ABS)
    # holes: X-SCAPE's Colorless (run_prod_jet_single.py, run_prod_vacuum.py) hadronizes them into hadrons
    # with pstat -1 (E > 0) -> JETSCAPE's hadron-level subtraction: spectra positive - negative, jets of the
    # positive hadrons minus the negative hadrons in the cone (charged ones for charged jets, exactly; visible
    # ones for full jets); no negative hadrons (vacuum): nothing to subtract
    hneg = pst < 0
    hadron_holes = bool(hneg.any())
    if hole_partons and not hadron_holes:
        raise RuntimeError(f"auau_raa.py: {path} has the medium's holes but no hole hadrons (pstat -1): this analysis "
                 "subtracts the holes at hadron level only (2204.01163 eq. 28; Colorless's negative pass). "
                 "Files of the chain with initial-state radiation (iColored, parton-level subtraction) are "
                 "analysed on branch oo_rhic_run")
    sgn = np.where(hneg, -1.0, 1.0)
    pos = ~hneg
    def neg_rows(sel):
        return np.column_stack([ev[sel], pa[sel]]) if sel.any() else np.zeros((0, 5))
    out = {"_hole_mode": np.array([[1.0 if hadron_holes else 0.0]] * n)}
    m = (np.abs(pid) == 211) & (np.abs(eta) < 0.35)
    out["pion"] = K.hist_per_event(ev[m], pt[m], PI_EDGES, n, sgn[m]) / 2.0
    m = ch & (np.abs(eta) < 1.0)
    out["had"] = K.hist_per_event(ev[m], pt[m], HAD_EDGES, n, sgn[m])
    # STAR's acceptances: pi+- |y| < 0.5 (1110.0579), (h+ + h-)/2 |eta| < 0.5 (nucl-ex/0305015)
    E_, pz_ = pa[:, 0], pa[:, 3]
    y = 0.5 * np.log(np.clip(E_ + pz_, 1e-12, None) / np.clip(E_ - pz_, 1e-12, None))
    m = (np.abs(pid) == 211) & (np.abs(y) < 0.5)
    out["pion_star"] = K.hist_per_event(ev[m], pt[m], STAR_PI_EDGES, n, sgn[m]) / 2.0
    m = ch & (np.abs(eta) < 0.5)
    out["had_star"] = K.hist_per_event(ev[m], pt[m], STAR_H_EDGES, n, sgn[m]) / 2.0
    mc = ch & (pt > CONST_PTMIN) & (np.abs(eta) < 1.0)
    mneg_c = mc & hneg
    mc = mc & pos
    for R in (0.2, 0.3, 0.4):
        je, jpt, jeta, jphi, jx, jy = J.antikt(pa[mc], ev[mc], n, R, ptmin=CHJ_EDGES[0] * 0.5, full=True)
        jsub = J.subtract_negatives(je, jeta, jphi, jx, jy, neg_rows(mneg_c), R)
        k = np.abs(jeta) < 1.0 - R
        out[f"chjet_R{R}"] = K.hist_per_event(je[k], jsub[k], CHJ_EDGES, n)
        out[f"chjet_R{R}_raw"] = K.hist_per_event(je[k], jpt[k], CHJ_EDGES, n)              # holes not subtracted
        lk = lead_ok(je, jeta, jphi, ev[mc], pt[mc], eta[mc], phi[mc], R)
        out[f"chjet_R{R}_lead5"] = K.hist_per_event(je[k & lk], jsub[k & lk], CHJ_EDGES, n)
        out[f"chjet_R{R}_lead5_raw"] = K.hist_per_event(je[k & lk], jpt[k & lk], CHJ_EDGES, n)
    vis = ~np.isin(np.abs(pid), INVISIBLE) & (pt > CONST_PTMIN) & (np.abs(eta) < 1.0)
    vneg = vis & hneg
    vis = vis & pos
    je, jpt, jeta, jphi, jx, jy = J.antikt(pa[vis], ev[vis], n, 0.4, ptmin=FJ_EDGES[0] * 0.5, full=True)
    jsub = J.subtract_negatives(je, jeta, jphi, jx, jy, neg_rows(vneg), 0.4)
    k = np.abs(jeta) < 0.5
    out["fjet_R0.4"] = K.hist_per_event(je[k], jsub[k], FJ_EDGES, n)
    out["fjet_R0.4_raw"] = K.hist_per_event(je[k], jpt[k], FJ_EDGES, n)                     # holes not subtracted
    if ns != n_units:                                   # samples -> events, weight 1/N_hadronized samples
        for key, v in out.items():
            out[key] = v[:n_units] if key == "_hole_mode" else H.mean_over_samples(v, unit_of, ca, n_units)
    n = n_units
    # bulk at mid-rapidity (Au+Au only): charged dN/deta |eta| < 0.5, <pT> of pi, K, p (|y| < 0.5 ~ |eta|)
    bulk = None
    if ycut and os.path.exists(bf):
        with h5py.File(bf) as hb:
            pb, cb, pidb = D.units(hb, n, charged=False, with_pid=True)
        ptb, etab, _ = K.pt_eta_phi(pb)
        mid = np.abs(etab) < 0.5
        chb = np.isin(np.abs(pidb), H.CHARGED_ABS)
        bulk = {"n_ev": n, "nch_mid": float((mid & chb).sum())}
        for nm, code in (("pi", 211), ("K", 321), ("p", 2212)):
            s = mid & (np.abs(pidb) == code)
            bulk[f"{nm}_n"] = float(s.sum()); bulk[f"{nm}_pt"] = float(ptb[s].sum())
    return bins, sig, nacc, win, pthat, keep, out, bulk, grp


def collect(fs, j):
    with ProcessPoolExecutor(max_workers=j, **D.pool_kwargs(fs)) as ex:
        res = list(ex.map(one_file, fs))
    wl, sigma, index = S.pooled_window_sigma([r[:3] for r in res])
    win, pth, keep, rows, bulk, grp = [], [], [], {}, [], []
    for fi, ((bins, sig, na, w, p, kp, o, bk, gr), g) in enumerate(zip(res, index)):
        win.append(g[w]); pth.append(p); keep.append(kp)
        grp.append(np.stack([np.full(len(gr), fi), gr], 1))
        for k, v in o.items():
            rows.setdefault(k, []).append(v)
        if bk:
            bulk.append(bk)
    win, pth, keep = np.concatenate(win), np.concatenate(pth), np.concatenate(keep)
    # gwin: the event's rule group, the widest window containing its piece (index into wl; = its own
    # window without overlaps), the unit of the minimum-entries rule (as oo_analysis_rhic.py)
    w, _, _, gwin, _, _ = S.stitch_pieces(wl, win, pth, sigma)
    w = w * keep
    # errors: the weighted contributions summed per error group (an event, or the events sharing one reused
    # medium), then added in quadrature over the groups; one event per group = the per-event formula
    gidx, ng = S.error_groups(np.concatenate(grp))
    raw = {"w": w, "keep": keep, "gwin": np.asarray(gwin, int), "wl": wl, "gidx": gidx,
           "ng": ng, "rows": {k: np.concatenate(v) for k, v in rows.items()}}
    return raw, len(win), int(keep.sum()), wl, bulk


entries = R.entries
window_use = R.window_use
spectrum = R.spectrum


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--auau-glob", default=None, dest="auau_glob",
                    help="glob of the Au+Au jet_frag files (default: the files in $AUAU_RUN1 or one level below it)")
    ap.add_argument("--pp-glob", default=None, dest="pp_glob",
                    help="glob of the p+p jet_frag files (default: the files in $PP19_ROOT or one level below it)")
    ap.add_argument("--medium", choices=("3d", "2d"), default="3d",
                    help="which Au+Au sample the default input is: 3d, run 1 ($AUAU_RUN1), or 2d, the same parts "
                         "on the 2+1D medium ($AUAU_RUN1_2D, run_validation.sh --medium 2d); the default tag "
                         "follows (run1 / run1_2d)")
    ap.add_argument("--tag", default=None, help="output tag: results/auau_raa_<tag>.json (default run1, with "
                                                  "--medium 2d run1_2d)")
    ap.add_argument("-j", type=int, default=8)
    ap.add_argument("--min-entries", type=int, default=0, dest="min_entries",
                    help="stitching rule: a window enters a bin only where the p+p reference (--min-entries-on "
                         "both: also Au+Au) has at least this many events with entries there; 0 = off (every "
                         "window in every bin). Output results/auau_raa_<tag>_min<N>[both].json")
    ap.add_argument("--min-entries-on", choices=("pp", "both"), default="pp", dest="min_on",
                    help="which samples' entries the rule counts: the p+p reference (default; counting the "
                         "suppressed Au+Au entries biases R_AA upward) or both")
    D.add_decay_to_option(ap)
    a = ap.parse_args(argv)
    D.set_decay_to(a)
    aa_env, aa_root = ("AUAU_RUN1_2D", AUAU_RUN1_2D) if a.medium == "2d" else ("AUAU_RUN1", AUAU_RUN1)
    if a.tag is None:
        a.tag = "run1_2d" if a.medium == "2d" else "run1"
    if not (a.auau_glob or aa_root) or not (a.pp_glob or PP19_ROOT):
        sys.exit(f"auau_raa.py: give --auau-glob and --pp-glob, or set {aa_env} and PP19_ROOT")
    # the environment roots: files directly in the folder or one level below it
    fa, la = (files(a.auau_glob), a.auau_glob) if a.auau_glob else from_root(aa_root)
    fp, lp = (files(a.pp_glob), a.pp_glob) if a.pp_glob else from_root(PP19_ROOT)
    ga = a.auau_glob or os.path.join(aa_root, la)
    gp = a.pp_glob or os.path.join(PP19_ROOT, lp)
    if not fa:
        sys.exit(f"auau_raa.py: no finished Au+Au jobs in {ga}")
    RA, na, _, wla, bulk = collect(fa, a.j)
    if not fp:
        sys.exit(f"auau_raa.py: no finished p+p jobs in {gp}")
    RP, npp, npk, wlp, _ = collect(fp, a.j)
    edges = {"pion": PI_EDGES, "had": HAD_EDGES, "fjet_R0.4": FJ_EDGES, "pion_star": STAR_PI_EDGES, "had_star": STAR_H_EDGES}
    hole_hadrons = RA["rows"]["_hole_mode"].max() > 0
    out = {"tag": a.tag, "auau_events": na, "auau_files": len(fa), "auau_windows": wla,
           "pp_events": npp, "pp_events_in_cut": npk, "medium": a.medium,
           "auau_glob": symbolic(a.auau_glob or la, a.auau_glob, aa_env),
           "pp_glob": symbolic(a.pp_glob or lp, a.pp_glob, "PP19_ROOT"),
           "hole_subtraction": "hadron level (pstat < 0 hadrons)" if hole_hadrons else "none (no negative hadrons)",
           "min_entries": a.min_entries, "min_entries_on": a.min_on if a.min_entries > 0 else None,
           "decay_to": repr(D.DECAY_TO), "raa": {}}
    # STAR's R_AA^Pythia (2006.00582 Sec. X B): the leading-track cut on the Au+Au jets only, "No p_T,lead
    # cut is imposed on this reference jet population" -> Au+Au (lead > 5) / p+p (no lead cut)
    pairs = [(k, k, k) for k in RA["rows"] if k != "_hole_mode"]
    pairs += [(f"chjet_R{R}_star{sfx}", f"chjet_R{R}_lead5{sfx}", f"chjet_R{R}{sfx}")
              for R in (0.2, 0.3, 0.4) for sfx in ("", "_raw")]
    for name, ka, kp in pairs:
        e = edges.get(ka, CHJ_EDGES)
        use = window_use(entries(RA, ka), entries(RP, kp), a.min_entries, a.min_on) if a.min_entries > 0 else None
        a_, ea, ea_ev = spectrum(RA, ka, use); p_, ep, ep_ev = spectrum(RP, kp, use)
        r = np.divide(a_, p_, out=np.full_like(a_, np.nan), where=p_ > 0)
        er, er_ev = (r * np.sqrt(np.divide(x, a_, out=np.zeros_like(a_), where=a_ > 0) ** 2
                                 + np.divide(y, p_, out=np.zeros_like(p_), where=p_ > 0) ** 2)
                     for x, y in ((ea, ep), (ea_ev, ep_ev)))
        res = {"edges": e.tolist(), "raa": r.tolist(), "err": er.tolist(), "err_event": er_ev.tolist(),
               "auau": a_.tolist(), "pp": p_.tolist()}
        # effective number of events per bin, (sum w)^2 / sum w^2: few events with large weights (a low
        # window's rare entries) give a small n_eff, and there the error from the squared weights is unreliable
        for tag, s_, e_ in (("auau", a_, ea_ev), ("pp", p_, ep_ev)):
            res[f"neff_{tag}"] = np.round(np.divide(s_ ** 2, e_ ** 2, out=np.zeros_like(s_), where=e_ > 0), 1).tolist()
        if use is not None:      # diagnostics: the share of each sample's yield in the windows left out
            tots = {}
            for tag, R_, k_, s_ in (("auau", RA, ka, a_), ("pp", RP, kp, p_)):
                tot = tots[tag] = spectrum(R_, k_)[0]
                res[f"dropped_share_{tag}"] = np.round(np.divide(tot - s_, tot, out=np.zeros_like(tot),
                                                                 where=tot != 0), 4).tolist()
            res["flag_dropped"] = [max(x, y) > DROP_FLAG for x, y in
                                   zip(res["dropped_share_auau"], res["dropped_share_pp"])]
            res["raa_norule"] = np.divide(tots["auau"], tots["pp"], out=np.full_like(a_, np.nan),
                                          where=tots["pp"] > 0).tolist()
        out["raa"][name] = res
    if bulk:
        nev = sum(b["n_ev"] for b in bulk)
        out["bulk_0_10"] = {"events": nev, "dnch_deta_mid": sum(b["nch_mid"] for b in bulk) / nev,
                            **{f"mean_pt_{nm}": sum(b[f"{nm}_pt"] for b in bulk) / max(sum(b[f"{nm}_n"] for b in bulk), 1)
                               for nm in ("pi", "K", "p")}}
    P.RESULTS.mkdir(exist_ok=True)
    tag = a.tag
    fn = P.RESULTS / (f"auau_raa_{tag}.json" if a.min_entries <= 0 else f"auau_raa_{tag}_min{a.min_entries}{'both' if a.min_on == 'both' else ''}.json")
    fn.write_text(json.dumps(out, indent=1))
    print(f"{tag}: {na} Au+Au events ({len(fa)} files, windows {wla}); p+p {npp} events ({npk} in |y| < {YMAX:g}) -> {fn}")
    for k, v in out["raa"].items():
        print(f"  {k:16s} " + " ".join(f"{x:.2f}" if np.isfinite(x) else "  - " for x in v["raa"]))
    if bulk:
        print("  bulk 0-10 %:", {k: round(v, 3) for k, v in out["bulk_0_10"].items()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
