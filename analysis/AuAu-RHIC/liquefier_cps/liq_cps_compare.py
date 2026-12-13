#!/usr/bin/env python3
"""
analysis/AuAu-RHIC/liquefier_cps/liq_cps_compare.py -- does Colorless's close-pair shift (CPS) suppress
the high-pT hadrons?  Arm A (no liquefier) against arm C (liquefier + jet hydro leg), same AA22 energy
loss, same pTHat window, Colorless with the shift in both.

    python liq_cps_compare.py --arm-a DIR_A --arm-c DIR_C [--tag TAG] [--max-events N]
    -> results/liq_cps[_TAG].json            (what the notebook draws)
       data/liq_cps[_TAG]_events.npz         (per-event values, for the paired plots)

The test (arXiv:2204.01163 App. C.1 says the shift "does not affect the hard partons ... no effect on the
single hadron spectrum"):

* A: run_prod_jet_single.py, one hydro leg, Matter + LBT with recoils and holes, no liquefier: Colorless
  gets every positive final parton (pstat >= 0), hundreds per central event, and the shift fires often.
* C: run_prod_jet.py, two legs, the liquefier (e_threshold 2 GeV in the fluid frame) takes the holes
  (pstat -17) and the soft positive partons (-11) into MUSIC_2: Colorless gets a handful of partons and
  the shift hardly fires.  The energy loss runs in MUSIC_1 in both arms (no back-reaction), so the hard
  partons are statistically the same.
* Same seeds give the same medium and hard process in the two drivers (checked: Ncoll, b, pTHat and the
  initiators agree event by event), so events with the same (job seed, event) are paired; LBT's random
  numbers diverge after that.

What is computed, per event (every event weighs the same; event_weight is used if not 1):

* partons (the jet file's partons/, PARTON_COLUMNS): the leading final parton pT over pstat >= 0 (all y,
  and |y| < 1), in C also including the liquefied ones (pstat -11, "before the liquefier"); the number
  and energy of the positive partons, holes (-1), liquefied (-11, -17); the CPS firings, replayed with
  ColorlessHadronization.cc's loop (|dp| < 4 Lambda_QCD = 0.8 GeV, the larger-|pz| parton gets
  +-0.8 GeV in pz, the outer parton's momentum read once per outer step) on the positive partons in
  stored order (an estimate: Colorless's own order and its beam remnants are not stored), and the energy
  they add.
* hadrons (jet_frag, every Colorless fragmentation; |eta| < --eta-max, default 1): spectra dN/(dpT deta)
  of the positive charged hadrons and of all hadrons (|pid| > 100 at the decay level read: with the
  default 'auto' -> 'standard', pi0 and eta are decayed, so "all" has no pi0; --decay-to pi0_stable
  keeps them), the negative (hole) hadrons of A, the leading charged hadron pT of each fragmentation,
  and the yields above 5 and 10 GeV; for the low pTHat windows also the leading charged hadron's
  fraction z = pT / pTHat and the yields above z = 0.3 and 0.5.  Fragmentations are averaged per event first (they are not events).
* C/A ratios with independent errors (all events), and the paired ratio on the shared events (errors
  from the per-event covariance).

The wake (C's bulk_jet - bulk_bg) and jets are not used here: only jet_frag is read.  Model results, not
vetted.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import re
import sys
from pathlib import Path

import h5py
import hdf5plugin  # noqa: F401
import numpy as np

from pyglacier.hadrons_h5 import PARTON_COLUMNS, HadronFile, HadronFileReader

HERE = Path(__file__).resolve().parent
COL = {c: i for i, c in enumerate(PARTON_COLUMNS)}
F_SHIFT = 4.0 * 0.2                                   # f * Lambda_QCD in ColorlessHadronization.cc
CHARGED_HADRONS = np.array([211, 321, 2212, 3222, 3112, 3312, 3334])   # stable charged hadrons, no leptons

PT_EDGES = np.array([0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 18, 20, 23, 26, 30, 35, 40],
                    float)
LEAD_H_EDGES = np.array([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 18, 20, 23, 26, 30, 35, 40], float)
LEAD_P_EDGES = np.arange(0, 52, 2.0)
NPOS_EDGES = np.array([0, 2, 4, 6, 8, 10, 15, 20, 30, 50, 75, 100, 150, 200, 300, 500, 1000], float)
FIRE_EDGES = np.array([0, 1, 2, 3, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000], float)
THRESHOLDS = (5.0, 10.0)
Z_THRESHOLDS = (0.3, 0.5)                             # hadron pT / pTHat, for the low pTHat windows
ZLEAD_EDGES = np.round(np.arange(0, 1.5001, 0.05), 3)


# ----------------------------------------------------------------------------------------------- partons
def cps_replay(p, shift=None):
    """ColorlessHadronization.cc's close-pair loop on the momenta p (n, 4: E px py pz), in place; shift: the
    step and the pair threshold in GeV (default F_SHIFT = 4 Lambda_QCD, as in the C++). Returns (firings,
    energy added)."""
    F_SHIFT = globals()["F_SHIFT"] if shift is None else float(shift)
    n = len(p)
    if n < 2:
        return 0, 0.0
    e0 = p[:, 0].sum()
    fires = 0
    for i in range(n - 1):
        px, py, pz, ee = p[i, 1], p[i, 2], p[i, 3], p[i, 0]       # read once, as in the C++
        q = p[i + 1:]
        d = np.sqrt((px - q[:, 1]) ** 2 + (py - q[:, 2]) ** 2 + (pz - q[:, 3]) ** 2)
        hit = np.nonzero(d < F_SHIFT)[0]
        if not len(hit):
            continue
        fires += len(hit)
        for j in hit:                                              # in order: j's own pz may change
            p2z = q[j, 3]
            if abs(pz) >= abs(p2z):                               # the outer parton, from its stale values
                s = F_SHIFT if pz >= 0 else -F_SHIFT
                p[i, 3] = pz + s
                p[i, 0] = np.sqrt(ee * ee + 2 * pz * s + s * s)
            else:
                s = F_SHIFT if p2z >= 0 else -F_SHIFT
                e2 = q[j, 0]
                q[j, 3] = p2z + s
                q[j, 0] = np.sqrt(e2 * e2 + 2 * p2z * s + s * s)
    return fires, float(p[:, 0].sum() - e0)


def parton_record(P):
    """Per-event parton quantities from the partons/ rows of one event."""
    P = np.asarray(P, float)
    st = P[:, COL["pstat"]].astype(int)
    E, px, py, pz = (P[:, COL[c]] for c in ("E", "px", "py", "pz"))
    pt = np.hypot(px, py)
    y = 0.5 * np.log(np.maximum(E + pz, 1e-12) / np.maximum(E - pz, 1e-12))
    pos = st >= 0
    liq = st == -11

    def lead(m):
        return float(pt[m].max()) if m.any() else 0.0

    fires, efire = cps_replay(P[pos][:, [COL["E"], COL["px"], COL["py"], COL["pz"]]].copy())
    hole = st == -1
    fires_h, efire_h = cps_replay(P[hole][:, [COL["E"], COL["px"], COL["py"], COL["pz"]]].copy())
    return dict(
        lead_pos=lead(pos), lead_pos_y1=lead(pos & (np.abs(y) < 1)), lead_preliq=lead(pos | liq),
        n_pos=int(pos.sum()), E_pos=float(E[pos].sum()),
        n_hole=int(hole.sum()), E_hole=float(E[hole].sum()),
        n_liq=int(liq.sum()), E_liq=float(E[liq].sum()),
        n_liq_hole=int((st == -17).sum()), n_miss=int((st == -13).sum()),
        n_fire=fires, E_fire=efire, n_fire_holes=fires_h, E_fire_holes=efire_h,
    )


# ----------------------------------------------------------------------------------------------- hadrons
def per_sample_hist(values, sample, nsamp, edges, w=None):
    out = np.zeros((nsamp, len(edges) - 1))
    b = np.searchsorted(edges, values, side="right") - 1
    ok = (b >= 0) & (b < len(edges) - 1)
    np.add.at(out, (sample[ok], b[ok]), 1.0 if w is None else w[ok])
    return out


def hadron_block(rd, events, eta_max, pthat):
    """Per-event hadron histograms for a block of global events (fragmentations averaged); pthat: the
    block's events' pTHat, for the fractions z = pT / pTHat."""
    arr = rd.hadron_array("jet_frag", events=events, mask=lambda ev, info: np.abs(ev.eta) < eta_max,
                          positions=False)
    so = np.asarray(arr.sample_offsets)
    nsamp = len(so) - 1
    sample = np.repeat(np.arange(nsamp), np.diff(so))
    p = np.asarray(arr.p, float)
    pt = np.hypot(p[:, 1], p[:, 2])
    apid = np.abs(np.asarray(arr.pid))
    pos = np.asarray(arr.pstat) >= 0
    ch = np.isin(apid, CHARGED_HADRONS)
    had = apid > 100
    h_ch = per_sample_hist(pt[pos & ch], sample[pos & ch], nsamp, PT_EDGES)
    h_had = per_sample_hist(pt[pos & had], sample[pos & had], nsamp, PT_EDGES)
    h_neg = per_sample_hist(pt[~pos & ch], sample[~pos & ch], nsamp, PT_EDGES)
    lead = np.zeros(nsamp)
    m = pos & ch
    np.maximum.at(lead, sample[m], pt[m])
    h_lead = per_sample_hist(lead, np.arange(nsamp), nsamp, LEAD_H_EDGES)
    gt = np.stack([per_sample_hist(pt[m], sample[m], nsamp, np.array([t, np.inf]))[:, 0] for t in THRESHOLDS], 1)
    gt_had = np.stack([per_sample_hist(pt[pos & had], sample[pos & had], nsamp, np.array([t, np.inf]))[:, 0]
                       for t in THRESHOLDS], 1)
    uo = np.asarray(arr.info["unit_offsets"])                # samples of each event
    ev = np.asarray(arr.info["units"]["event"])
    pth_s = np.repeat(np.asarray(pthat, float), np.diff(uo))  # pTHat of each sample
    z = pt / pth_s[sample]
    gtz = np.stack([per_sample_hist(z[m], sample[m], nsamp, np.array([t, np.inf]))[:, 0] for t in Z_THRESHOLDS], 1)
    h_zlead = per_sample_hist(lead / pth_s, np.arange(nsamp), nsamp, ZLEAD_EDGES)

    def avg(x):
        s = np.add.reduceat(x, uo[:-1], axis=0) if len(x) else x
        n = np.diff(uo).reshape((-1,) + (1,) * (x.ndim - 1))
        return s / np.maximum(n, 1)

    return ev, dict(ch=avg(h_ch), had=avg(h_had), neg_ch=avg(h_neg), lead_ch=avg(h_lead),
                    n_ch_gt=avg(gt), n_had_gt=avg(gt_had), n_ch_gtz=avg(gtz), zlead_ch=avg(h_zlead),
                    n_frag=np.diff(uo))


# ----------------------------------------------------------------------------------------------- one arm
def job_seed(path):
    with h5py.File(path, "r") as f:
        for k in ("prod_seed", "seed"):
            if k in f.attrs:
                return int(f.attrs[k])
    m = re.search(r"seed(\d+)", Path(path).name)
    return int(m.group(1)) if m else -1


def read_arm(src, decay_to, eta_max, max_events, block=400, label=""):
    rd = HadronFileReader(src, decay_to=decay_to)
    n = rd.n_events if max_events is None else min(rd.n_events, max_events)
    rec = {k: [] for k in ("job_seed", "local_event", "pthat", "weight", "glauber_b")}
    par = []
    meta_files = []
    for i, stem in enumerate(rd.stems):
        g0 = rd.global_event(i, 0)
        if g0 >= n:
            break
        path = f"{stem}_hadrons_jet_frag.h5"
        seed = job_seed(path)
        with HadronFile(path) as hf, h5py.File(path, "r") as f:
            u = f["units"]
            nloc = min(hf.n_units, n - g0)
            pthat = u["pthat"][:nloc]
            w = u["event_weight"][:nloc] if "event_weight" in u else np.ones(nloc)
            b = u["glauber_b"][:nloc] if "glauber_b" in u else np.full(nloc, np.nan)
            units = u["unit"][:nloc] if "unit" in u else np.arange(nloc)
            meta_files.append(dict(file=Path(path).name, seed=seed, events=int(nloc),
                                   eloss_tstart=(_attr(f, "eloss_tstart") if "eloss_tstart" in f.attrs
                                                 else float(u["eloss_tstart"][0]) if "eloss_tstart" in u else None),
                                   decay_level=_attr(f, "decay_level"),
                                   glacier_version=_attr(f, "glacier_version"),
                                   hadronize_xml_jethad=_jethad(_attr(f, "hadronize_xml"))))
            for loc in range(nloc):
                par.append(parton_record(hf.partons(int(units[loc]))))
        rec["job_seed"] += [seed] * nloc
        rec["local_event"] += list(range(nloc))
        rec["pthat"] += list(pthat)
        rec["weight"] += list(w)
        rec["glauber_b"] += list(b)
        print(f"  {label} {Path(path).name}: {nloc} events, partons read", file=sys.stderr)
    ev = {k: np.asarray(v) for k, v in rec.items()}
    for k in par[0]:
        ev[k] = np.asarray([r[k] for r in par])
    hb = {}
    for s in range(0, n, block):
        e, h = hadron_block(rd, range(s, min(n, s + block)), eta_max, ev["pthat"][s:min(n, s + block)])
        assert np.array_equal(e, np.arange(s, min(n, s + block))), "events missing in the jet_frag file"
        for k, v in h.items():
            hb.setdefault(k, []).append(v)
        print(f"  {label} hadrons: {min(n, s + block)}/{n} events", file=sys.stderr)
    for k, v in hb.items():
        ev[k] = np.concatenate(v)
    rd.close()
    return ev, meta_files


def _attr(f, k):
    v = f.attrs.get(k)
    if isinstance(v, bytes):
        v = v.decode()
    if isinstance(v, np.generic):
        v = v.item()
    return v


def _jethad(xml):
    if not xml:
        return None
    m = re.search(r"<JetHadronization>.*?</JetHadronization>", xml, re.S)
    return re.sub(r"\s+", " ", m.group(0)) if m else None


# ----------------------------------------------------------------------------------------------- statistics
def mean_err(x, w):
    """Weighted mean over events (axis 0) and its error from the event-to-event spread."""
    x = np.asarray(x, float)
    w = np.asarray(w, float).reshape((-1,) + (1,) * (x.ndim - 1))
    sw = w.sum()
    m = (w * x).sum(0) / sw
    neff = sw ** 2 / (w ** 2).sum()
    var = (w * (x - m) ** 2).sum(0) / sw
    return m, np.sqrt(var / max(neff - 1, 1))


def ratio(a, ea, c, ec):
    with np.errstate(divide="ignore", invalid="ignore"):
        r = c / a
        e = np.abs(r) * np.sqrt((ec / c) ** 2 + (ea / a) ** 2)
    return np.where(a > 0, r, np.nan), np.where(a > 0, e, np.nan)


def paired_ratio(xa, xc):
    """C/A on paired events: mean ratio and its error from the per-event covariance."""
    xa, xc = np.asarray(xa, float), np.asarray(xc, float)
    n = len(xa)
    ma, mc = xa.mean(0), xc.mean(0)
    va, vc = xa.var(0, ddof=1) / n, xc.var(0, ddof=1) / n
    cov = ((xa - ma) * (xc - mc)).sum(0) / (n - 1) / n
    with np.errstate(divide="ignore", invalid="ignore"):
        r = mc / ma
        e = np.abs(r) * np.sqrt(vc / mc ** 2 + va / ma ** 2 - 2 * cov / (ma * mc))
        rho = cov / np.sqrt(va * vc)
    return np.where(ma > 0, r, np.nan), np.where(ma > 0, e, np.nan), rho


def hist_events(x, edges, w):
    """Per-event one-hot histogram of a per-event scalar, as a density (1/N dN/dx)."""
    b = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, len(edges) - 2)
    oh = np.zeros((len(x), len(edges) - 1))
    oh[np.arange(len(x)), b] = 1.0 / np.diff(edges)[b]
    return oh


def jl(x):
    return [None if (isinstance(v, float) and not np.isfinite(v)) else v
            for v in np.asarray(x, float).round(8).tolist()] if np.ndim(x) else float(x)


# ----------------------------------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arm-a", required=True, help="arm A: run_prod_jet_single.py output (dir or glob)")
    ap.add_argument("--arm-c", required=True, help="arm C: run_prod_jet.py --hadrons-only output (dir or glob)")
    ap.add_argument("--decay-to", default="auto", help="the readers' decay level (default auto -> standard)")
    ap.add_argument("--eta-max", type=float, default=1.0, help="hadron |eta| cut (default 1)")
    ap.add_argument("--max-events", type=int, default=None, help="per arm, for tests")
    ap.add_argument("--tag", default="", help="output name suffix: results/liq_cps_TAG.json")
    ap.add_argument("--out", default=None, help="output JSON (default results/liq_cps[_TAG].json)")
    a = ap.parse_args(argv)

    sfx = f"_{a.tag}" if a.tag else ""
    out = Path(a.out) if a.out else HERE / "results" / f"liq_cps{sfx}.json"
    npz = HERE / "data" / f"liq_cps{sfx}_events.npz"
    out.parent.mkdir(parents=True, exist_ok=True)
    npz.parent.mkdir(parents=True, exist_ok=True)

    arms, metas = {}, {}
    for key, src in (("A", a.arm_a), ("C", a.arm_c)):
        print(f"arm {key}: {src}", file=sys.stderr)
        arms[key], metas[key] = read_arm(src, a.decay_to, a.eta_max, a.max_events, label=key)

    # the pairs: same job seed and event
    ka = {(s, e): i for i, (s, e) in enumerate(zip(arms["A"]["job_seed"], arms["A"]["local_event"]))}
    pairs = [(ka[(s, e)], j) for j, (s, e) in enumerate(zip(arms["C"]["job_seed"], arms["C"]["local_event"]))
             if (s, e) in ka]
    ia = np.array([p[0] for p in pairs], int)
    ic = np.array([p[1] for p in pairs], int)
    pthat_same = bool(len(ia) and np.allclose(arms["A"]["pthat"][ia], arms["C"]["pthat"][ic]))

    deta = 2 * a.eta_max
    res = dict(
        description="Liquefier / close-pair-shift test: arm A (no liquefier) vs arm C (liquefier + MUSIC_2), "
                    "central Au+Au 200 GeV, AA22 Type 3, Colorless with the shift. Model results, not vetted.",
        created=dt.datetime.now().isoformat(timespec="seconds"),
        command=" ".join([Path(sys.argv[0]).name] + sys.argv[1:]),
        cuts=dict(eta_max=a.eta_max, decay_to=a.decay_to, charged_hadrons=CHARGED_HADRONS.tolist(),
                  all_hadrons="|pid| > 100 at the decay level read", positive_partons="pstat >= 0",
                  cps_threshold_gev=F_SHIFT),
        edges=dict(pt=PT_EDGES.tolist(), lead_hadron=LEAD_H_EDGES.tolist(), lead_parton=LEAD_P_EDGES.tolist(),
                   n_pos=NPOS_EDGES.tolist(), firings=FIRE_EDGES.tolist(), zlead=ZLEAD_EDGES.tolist()),
        thresholds=list(THRESHOLDS), z_thresholds=list(Z_THRESHOLDS),
        arms={}, ratio_CA={}, paired=dict(n=len(pairs), pthat_identical=pthat_same),
    )
    scal = ("lead_pos", "lead_pos_y1", "lead_preliq", "n_pos", "E_pos", "n_hole", "E_hole", "n_liq", "E_liq",
            "n_liq_hole", "n_miss", "n_fire", "E_fire", "n_fire_holes", "E_fire_holes", "pthat")
    dists = dict(lead_pos=LEAD_P_EDGES, lead_pos_y1=LEAD_P_EDGES, lead_preliq=LEAD_P_EDGES,
                 n_pos=NPOS_EDGES, n_fire=FIRE_EDGES)
    per = {}
    for key, ev in arms.items():
        w = ev["weight"]
        r = dict(n_events=int(len(w)), files=metas[key], mean={}, dist={}, spec={})
        for s in scal:
            m, e = mean_err(ev[s], w)
            r["mean"][s] = [float(m), float(e)]
        for s, ed in dists.items():
            x = hist_events(ev[s], ed, w)
            per[(key, s)] = x
            m, e = mean_err(x, w)
            r["dist"][s] = dict(y=jl(m), err=jl(e))
        for s in ("ch", "had", "neg_ch"):
            x = ev[s] / np.diff(PT_EDGES) / deta
            per[(key, s)] = x
            m, e = mean_err(x, w)
            r["spec"][s] = dict(y=jl(m), err=jl(e))
        x = ev["lead_ch"] / np.diff(LEAD_H_EDGES)
        per[(key, "lead_ch")] = x
        m, e = mean_err(x, w)
        r["spec"]["lead_ch"] = dict(y=jl(m), err=jl(e))
        x = ev["zlead_ch"] / np.diff(ZLEAD_EDGES)
        per[(key, "zlead_ch")] = x
        m, e = mean_err(x, w)
        r["spec"]["zlead_ch"] = dict(y=jl(m), err=jl(e))
        per[(key, "n_ch_gtz")] = ev["n_ch_gtz"]
        m, e = mean_err(ev["n_ch_gtz"], w)
        r["mean"]["n_ch_gtz"] = dict(zip([f">{t:g}" for t in Z_THRESHOLDS], [[float(a_), float(b_)] for a_, b_ in zip(m, e)]))
        for s in ("n_ch_gt", "n_had_gt"):
            per[(key, s)] = ev[s]
            m, e = mean_err(ev[s], w)
            r["mean"][s] = dict(zip([f">{t:g}" for t in THRESHOLDS], [[float(a_), float(b_)] for a_, b_ in zip(m, e)]))
        r["mean"]["n_frag"] = float(np.mean(ev["n_frag"]))
        res["arms"][key] = r

    for s in ("lead_pos", "lead_pos_y1", "lead_preliq", "ch", "had", "lead_ch", "n_ch_gt", "n_had_gt",
              "zlead_ch", "n_ch_gtz"):
        ma, ea = mean_err(per[("A", s)], arms["A"]["weight"])
        mc, ec = mean_err(per[("C", s)], arms["C"]["weight"])
        rr, re_ = ratio(ma, ea, mc, ec)
        res["ratio_CA"][s] = dict(y=jl(rr), err=jl(re_))
        if len(pairs) > 2:
            pr, pe, rho = paired_ratio(per[("A", s)][ia], per[("C", s)][ic])
            res["paired"][s] = dict(y=jl(pr), err=jl(pe), rho=jl(rho))
    if len(pairs):
        d = arms["C"]["lead_pos"][ic] - arms["A"]["lead_pos"][ia]
        res["paired"]["lead_pos_diff"] = dict(mean=float(d.mean()), sd=float(d.std()),
                                              frac_equal=float(np.mean(np.abs(d) < 1e-3)),
                                              initiator_identical=pthat_same)

    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    np.savez_compressed(npz, **{f"{k}_{s}": v for k, ev in arms.items() for s, v in ev.items()},
                        pair_a=ia, pair_c=ic)
    print(f"wrote {out}\n      {npz}", file=sys.stderr)
    for key in ("A", "C"):
        m = res["arms"][key]["mean"]
        print(f"{key}: {res['arms'][key]['n_events']} events, lead parton {m['lead_pos'][0]:.2f}+-{m['lead_pos'][1]:.2f}"
              f" GeV, positive partons {m['n_pos'][0]:.1f}, CPS firings {m['n_fire'][0]:.1f} "
              f"(+{m['E_fire'][0]:.1f} GeV), ch > 10 GeV {m['n_ch_gt']['>10'][0]:.3f}+-{m['n_ch_gt']['>10'][1]:.3f}, "
              f"ch z > 0.5 {m['n_ch_gtz']['>0.5'][0]:.4f}+-{m['n_ch_gtz']['>0.5'][1]:.4f}")
    print(f"paired events: {len(pairs)} (pTHat identical: {pthat_same})")


if __name__ == "__main__":
    main()
