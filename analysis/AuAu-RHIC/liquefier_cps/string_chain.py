#!/usr/bin/env python3
"""string_chain.py -- what the leading parton is strung to in Colorless, arm by arm.

Rebuilds ColorlessHadronization.cc's colour chains (X-SCAPE, DoHadronization, positive pass) from the stored
partons of one window: the positive partons (pstat 0, 1, 22 with take_recoil) in stored order; quarks paired by
smallest Delta R (fjcore: rapidity, phi), an unpaired quark tied to a beam-remnant quark (pT (0.2, 0.2), pz =
+-sqrt(s)/6 with a random sign per event), two remnants if there is no quark; each gluon to the string with the
smallest mean Delta R to its two ends; each chain built greedily by nearest Delta R from its first end. The
close-pair shift is then replayed (liq_cps_compare.cps_replay, after the colours, as in the C++) for the arms
with the shift on.

Per event, for the leading positive parton (largest pT): its colour neighbours in the chain, and for each the
string segment between them (a quark end gives its full momentum, a gluon half to each of its two segments):
the segment's invariant mass, the neighbour's rapidity difference and whether it is a remnant; the smaller
segment mass of the leading parton is `m_seg`. Also `pool`: the summed pT of the other partons within
Delta R < 0.1 of the leading one (after the shift), the collinear soft momentum near it.

Whole strings: PYTHIA (HadronLevel:mStringMin = 1 GeV) turns a colour singlet lighter than 1 GeV plus its two
end constituent masses into a ministring, one or two primary hadrons carrying the system's momentum. Per event:
the number of strings and of such ministrings, the ministrings above z = 0.3, 0.5 (system pT / pTHat, |eta| < 1),
and the colour-neighbour pairs below FragmentationSystems:mJoin = 0.3 GeV (a gluon at half its momentum), which
PYTHIA joins into one parton (counted once, before any joining).

The hard partner: the hardest other parton within Delta R < 0.4 of the leading one with pT > max(2 GeV, 0.1 x
the leading pT), from the unshifted momenta the colours are built from. Per event: whether it exists, whether it
is the leading parton's colour neighbour, on its string, how many chain steps away, how many soft partons
(pT < 2 GeV) lie inside Delta R < 0.4 and closer than the partner, and the pT of the leading parton's harder
colour neighbour (a remnant counts as 0.28 GeV).

With --scan, A′'s partons with the shift at other values (f x 0.2 GeV, the C++ uses f = 4) as further arms.

Arms: A′ (A's partons, shift on), B (the same partons, shift off), C (C's partons, shift on). The per-event
hadron yields above z = 0.3, 0.5 come from liq_cps_compare.py's event files (data/liq_cps_<w>_BvsAp_events.npz:
A′ and B; _CvsAp_: C), matched by (job seed, event).

p+p: PP19 re-hadronized with Colorless, shift on (PP19_REHAD, as pp_z_ref.py), the Au+Au cut applied (either of
the two hardest partons at |y| < 1), for the windows that are a PP19 window (7-9, 9-11, 30-40 GeV, so all events
carry the same weight); its per-event hadron yields are computed here with the same reader and cuts.

    python string_chain.py w7_9 w30_40 [--max-events N]   # -> results/liq_cps_string_chain.json
Model results, not vetted.
"""
from __future__ import annotations

import argparse
import datetime as dt
import glob
import json
import os
import sys
from pathlib import Path

import h5py
import hdf5plugin  # noqa: F401
import numpy as np

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from liq_cps_compare import cps_replay, job_seed  # noqa: E402

LIQ = Path(os.environ.get("LIQ_PROD", Path.home() / "prod/AuAu-RHIC_liqtest"))
FILES = {
    **{w: {"A": f"{LIQ}/armA_low_rehad/{w}/*_hadrons_jet_frag.h5", "C": f"{LIQ}/armC_low/{w}/*_hadrons_jet_frag.h5"}
       for w in ("w7_9", "w9_11", "w11_15", "w15_20")},
    "w30_40": {"A": f"{LIQ}/armA_rehad/*_hadrons_jet_frag.h5",
               "C": f"{LIQ}/armC_fix/AuAu_0_10_jet_liqC_seed410010[1-5]_hadrons_jet_frag.h5"},
}
PP19 = Path(os.environ.get("PP19_REHAD", Path.home() / "prod/AuAu-RHIC_runs/rehad/PP19"))
PP_WINDOWS = {"w7_9": (7, 9), "w9_11": (9, 11), "w30_40": (30, 40)}    # PP19 windows: one weight per window
P_FAKE = 200.0 / 6.0                       # eCMforHadronization / 6
M_EDGES = np.array([0, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 20, 1000.0])
POOL_EDGES = np.array([0, 0.25, 0.5, 1, 2, 4, 8, 1000.0])


def rap(p):
    E, pz = p[..., 0], p[..., 3]
    return 0.5 * np.log(np.maximum(E + pz, 1e-12) / np.maximum(E - pz, 1e-12))


def dR(p, q):
    """fjcore delta_R between p (4,) and q (n, 4) (E px py pz)."""
    dphi = np.abs(np.arctan2(p[2], p[1]) - np.arctan2(q[..., 2], q[..., 1]))
    dphi = np.where(dphi > np.pi, 2 * np.pi - dphi, dphi)
    return np.hypot(rap(p) - rap(q), dphi)


def chains(p, pid, sign):
    """Colorless's colour chains: list of index lists (one per string), p extended by the remnants.
    Returns (chains, p_ext)."""
    p = [r for r in p]
    pid = list(pid)
    rem = np.array([np.sqrt(0.08 + P_FAKE ** 2), 0.2, 0.2, sign * P_FAKE])
    quarks = [i for i, x in enumerate(pid) if abs(x) <= 6]
    nq = len(quarks)
    nstr = max(int(nq / 2.0 + 0.6), 1)
    done = set()
    one, two = [], []
    if nq == 0:
        p.append(rem.copy()); pid.append(1); one.append(len(p) - 1)
        r2 = rem.copy(); r2[3] = -r2[3]
        p.append(r2); pid.append(1); two.append(len(p) - 1)
        done |= {len(p) - 1, len(p) - 2}
    P = np.array(p)
    for iq in quarks:
        if iq in done:
            continue
        done.add(iq)
        one.append(iq)
        cand = [j for j in quarks if j != iq and j not in done]
        if cand:
            d = dR(P[iq], P[cand])
            j = cand[int(np.argmin(d))]          # first minimum, as the C++ strict "<"
            done.add(j)
            two.append(j)
        else:
            p.append(rem.copy()); pid.append(1); two.append(len(p) - 1)
            done.add(len(p) - 1)
            P = np.array(p)
    P = np.array(p)
    assert len(one) == nstr == len(two), (len(one), nstr, len(two))
    gl = [i for i, x in enumerate(pid) if x == 21]
    mine = {}
    if gl:
        G = P[gl]
        dmean = np.stack([(dR(P[one[s]], G) + dR(P[two[s]], G)) / 2 for s in range(nstr)], 0)
        for k, g in enumerate(gl):
            mine[g] = int(np.argmin(dmean[:, k]))
    out = []
    for s in range(nstr):
        ch = [one[s]]
        left = [g for g in gl if mine[g] == s]
        while left:
            d = dR(P[ch[-1]], P[left])
            k = int(np.argmin(d))
            ch.append(left.pop(k))
        ch.append(two[s])
        out.append(ch)
    return out, P, np.array(pid)


def lead_segments(ch_list, P, pid, lead, n_real):
    """The leading parton's segments: list of (mass, dy, is_remnant, neighbour E)."""
    for ch in ch_list:
        if lead in ch:
            k = ch.index(lead)
            segs = []
            for kk in (k - 1, k + 1):
                if 0 <= kk < len(ch):
                    nb = ch[kk]
                    wl = 0.5 if pid[lead] == 21 else 1.0
                    wn = 0.5 if pid[nb] == 21 else 1.0
                    q = wl * P[lead] + wn * P[nb]
                    m2 = q[0] ** 2 - q[1] ** 2 - q[2] ** 2 - q[3] ** 2
                    segs.append((np.sqrt(max(m2, 0.0)), float(rap(P[nb]) - rap(P[lead])), nb >= n_real,
                                 float(P[nb][0])))
            return segs
    return []


M_CONST = {1: 0.33, 2: 0.33, 3: 0.5, 4: 1.5, 5: 4.8, 6: 173.0}   # PYTHIA constituent masses (approx.)


def strings_summary(ch_list, P, pid, pthat):
    n_mini = n_mini3 = n_mini5 = n_join = 0
    e_mini = 0.0
    for ch in ch_list:
        q = P[ch].sum(0)
        m2 = q[0] ** 2 - q[1] ** 2 - q[2] ** 2 - q[3] ** 2
        mend = M_CONST.get(abs(int(pid[ch[0]])), 0.33) + M_CONST.get(abs(int(pid[ch[-1]])), 0.33)
        if np.sqrt(max(m2, 0)) < 1.0 + mend:
            n_mini += 1
            e_mini += q[0]
            pt = np.hypot(q[1], q[2])
            eta = np.arcsinh(q[3] / max(pt, 1e-12))
            if abs(eta) < 1:
                n_mini3 += pt > 0.3 * pthat
                n_mini5 += pt > 0.5 * pthat
        for a_, b_ in zip(ch[:-1], ch[1:]):
            if pid[a_] == 21 or pid[b_] == 21:
                wa = 0.5 if pid[a_] == 21 else 1.0
                wb = 0.5 if pid[b_] == 21 else 1.0
                r = wa * P[a_] + wb * P[b_]
                if r[0] ** 2 - r[1] ** 2 - r[2] ** 2 - r[3] ** 2 < 0.09:
                    n_join += 1
    return dict(n_strings=len(ch_list), n_mini=n_mini, n_mini_z3=int(n_mini3), n_mini_z5=int(n_mini5),
                e_mini=float(e_mini), n_join=n_join)


def hard_partner(ch_list, P, lead, n_real, pt):
    """The leading parton's hard partner and its place in the colour chain (unshifted momenta)."""
    others = np.delete(np.arange(n_real), lead)
    chL = next(c for c in ch_list if lead in c)
    k = chL.index(lead)
    nbs = [chL[kk] for kk in (k - 1, k + 1) if 0 <= kk < len(chL)]
    nb_pt = max(float(np.hypot(P[x, 1], P[x, 2])) for x in nbs)
    out = dict(has_partner=False, partner_pt=0.0, partner_is_nb=False, partner_same_string=False,
               partner_steps=-1, n_soft_cone=0, n_soft_closer=0, nb_pt=nb_pt)
    if not len(others):
        return out
    dr = dR(P[lead], P[others])
    soft = pt[others] < 2.0
    out["n_soft_cone"] = int((soft & (dr < 0.4)).sum())
    cand = (pt[others] > max(2.0, 0.1 * pt[lead])) & (dr < 0.4)
    if not cand.any():
        return out
    j = int(np.argmax(np.where(cand, pt[others], -1)))
    H = int(others[j])
    out.update(has_partner=True, partner_pt=float(pt[H]), partner_is_nb=H in nbs, partner_same_string=H in chL,
               partner_steps=abs(chL.index(H) - k) if H in chL else -1,
               n_soft_closer=int((soft & (dr < dr[j])).sum()))
    return out


def event_quantities(rows, cols, shift, rng, pthat):
    st = rows[:, cols["pstat"]].astype(int)
    m = np.isin(st, (0, 1, 22))
    pid = rows[m, cols["pid"]].astype(int)
    p = rows[m][:, [cols["E"], cols["px"], cols["py"], cols["pz"]]].astype(float)
    qg = (np.abs(pid) <= 6) | (pid == 21)
    if not qg.any():
        return None
    sign = 1.0 if rng.random() > 0.5 else -1.0
    # colours from the unshifted momenta (photons take no part in the strings)
    idx = np.flatnonzero(qg)
    ch, Pext, pidx = chains(p[idx], pid[idx], sign)
    n_real = len(idx)
    pt = np.hypot(p[idx, 1], p[idx, 2])
    lead = int(np.argmax(pt))
    part = hard_partner(ch, Pext, lead, n_real, pt)
    # the shift on all positive partons, in stored order, after the colours; the remnants never pair
    if shift:
        ps = p.copy()
        cps_replay(ps, None if shift is True else float(shift))
        Pext = Pext.copy()
        Pext[:n_real] = ps[idx]
    segs = lead_segments(ch, Pext, pidx, lead, n_real)
    others = np.delete(np.arange(n_real), lead)
    pool = float(np.hypot(Pext[others, 1], Pext[others, 2])[dR(Pext[lead], Pext[others]) < 0.1].sum()) \
        if len(others) else 0.0
    k = int(np.argmin([s[0] for s in segs]))
    ss = strings_summary(ch, Pext, pidx, pthat)
    return dict(**ss, m_seg=segs[k][0], dy=segs[k][1], remnant=segs[k][2], e_nb=segs[k][3], n_seg=len(segs),
                lead_gluon=int(pidx[lead] == 21), lead_pt=float(pt[lead]), pool=pool,
                lead_lab=float(rap(Pext[lead])), **part)


def read_arm(pattern, shift, max_events, seed=12345):
    files = sorted(glob.glob(pattern))
    if not files:
        raise SystemExit(f"no files: {pattern}")
    rng = np.random.default_rng(seed)
    out, n_empty = [], 0
    for f in files:
        js = job_seed(f)
        with h5py.File(f, "r") as h:
            cols = {c: i for i, c in enumerate(h["partons"].attrs["columns"])}
            d = h["partons"]["data"][:]
            o = h["partons"]["offsets"][:]
            pth = h["units"]["pthat"][:]
        for e in range(len(o) - 1):
            q = event_quantities(d[o[e]:o[e + 1]], cols, shift, rng, float(pth[e]))
            if q is not None:
                q.update(job_seed=js, local_event=e)
                out.append(q)
            else:
                n_empty += 1
            if max_events and len(out) + n_empty >= max_events:
                return out, n_empty
    return out, n_empty


def read_pp(w, max_events, seed=12345, block=2000):
    """p+p events of window w with the |y| cut: (event list, {(seed, event): yields above z})."""
    from liq_cps_compare import hadron_block
    from pyglacier.hadrons_h5 import HadronFileReader
    lo, hi = PP_WINDOWS[w]
    rng = np.random.default_rng(seed)
    out, yields, n_empty = [], {}, 0
    for f in sorted(glob.glob(str(PP19 / "cl_shift" / "pp19_icdecays*" / "*_hadrons_jet_frag.h5"))):
        js = job_seed(f)
        with h5py.File(f, "r") as h:
            u = h["units"]
            pth = u["pthat"][:]
            acc = (np.abs(u["parton_y_lead"][:]) < 1) | (np.abs(u["parton_y_sub"][:]) < 1)
            cols = {c: i for i, c in enumerate(h["partons"].attrs["columns"])}
            d = h["partons"]["data"][:]
            o = h["partons"]["offsets"][:]
        sel = np.flatnonzero(acc & (pth >= lo) & (pth < hi))
        if max_events:
            sel = sel[:max(0, max_events - len(out) - n_empty)]
        if not len(sel):
            continue
        rd = HadronFileReader(f, decay_to="auto")
        for s0 in range(0, len(sel), block):
            es = sel[s0:s0 + block]
            ev, hb = hadron_block(rd, es.tolist(), 1.0, pth[es])
            assert np.array_equal(ev, es)
            for e, y in zip(es, hb["n_ch_gtz"]):
                yields[(js, int(e))] = y
        rd.close()
        for e in sel:
            q = event_quantities(d[o[e]:o[e + 1]], cols, True, rng, float(pth[e]))
            if q is None:
                n_empty += 1
                continue
            q.update(job_seed=js, local_event=int(e))
            out.append(q)
        if max_events and len(out) + n_empty >= max_events:
            break
    return out, yields, n_empty


def hadron_yields(w, pair, side):
    f = HERE / "data" / f"liq_cps_{w}_{pair}_events.npz"
    d = np.load(f)
    return {(int(s), int(e)): y for s, e, y in zip(d[f"{side}_job_seed"], d[f"{side}_local_event"],
                                                   d[f"{side}_n_ch_gtz"])}


def summarize(ev, yields):
    keys = [(q["job_seed"], q["local_event"]) for q in ev]
    have = [k in yields for k in keys]
    m = np.array([q["m_seg"] for q in ev])
    dy = np.abs(np.array([q["dy"] for q in ev]))
    rem = np.array([q["remnant"] for q in ev])
    pool = np.array([q["pool"] for q in ev])
    lt = np.array([q["lead_pt"] for q in ev])
    Y = np.array([yields[k] if h else [np.nan, np.nan] for k, h in zip(keys, have)])
    s = dict(n_events=len(ev), n_with_hadrons=int(sum(have)),
             m_seg_median=float(np.median(m)), m_seg_frac_lt1=float(np.mean(m < 1)), m_seg_frac_lt2=float(np.mean(m < 2)),
             m_over_pt_median=float(np.median(m / np.maximum(lt, 1e-9))),
             dy_median=float(np.median(dy)), frac_remnant=float(np.mean(rem)),
             pool_mean=float(pool.mean()), pool_median=float(np.median(pool)),
             lead_pt_mean=float(lt.mean()), frac_lead_gluon=float(np.mean([q["lead_gluon"] for q in ev])),
             **{k: float(np.mean([q[k] for q in ev])) for k in
                ("n_strings", "n_mini", "n_mini_z3", "n_mini_z5", "e_mini", "n_join")},
             hist_m_seg=np.histogram(m, M_EDGES)[0].tolist(), hist_pool=np.histogram(pool, POOL_EDGES)[0].tolist())
    hp = np.array([q["has_partner"] for q in ev])
    st = np.array([q["partner_steps"] for q in ev])
    s.update(partner_frac=float(hp.mean()),
             partner_pt_mean=float(np.mean([q["partner_pt"] for q in ev if q["has_partner"]])) if hp.any() else None,
             partner_is_nb=float(np.mean([q["partner_is_nb"] for q in ev if q["has_partner"]])) if hp.any() else None,
             partner_same_string=float(np.mean([q["partner_same_string"] for q in ev if q["has_partner"]]))
             if hp.any() else None,
             partner_steps_median=float(np.median(st[hp & (st >= 0)])) if (hp & (st >= 0)).any() else None,
             n_soft_cone=float(np.mean([q["n_soft_cone"] for q in ev])),
             n_soft_closer=float(np.mean([q["n_soft_closer"] for q in ev if q["has_partner"]])) if hp.any() else None,
             nb_pt_median=float(np.median([q["nb_pt"] for q in ev])))
    # the hadron yields in bins of m_seg and of pool
    for name, x, edges in (("by_m_seg", m, M_EDGES), ("by_pool", pool, POOL_EDGES)):
        rows = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            sel = (x >= lo) & (x < hi) & np.isfinite(Y[:, 0])
            n = int(sel.sum())
            rows.append(dict(lo=float(lo), hi=float(hi), n=n,
                             y=[float(Y[sel, i].mean()) if n else None for i in range(Y.shape[1])],
                             err=[float(Y[sel, i].std(ddof=1) / np.sqrt(n)) if n > 1 else None for i in range(Y.shape[1])]))
        s[name] = rows
    return s


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("windows", nargs="+", choices=sorted(FILES))
    ap.add_argument("--max-events", type=int, default=None, help="per arm, for tests")
    ap.add_argument("--scan", default="", help="shift factors f of the value scan to add as arms (A′'s partons, "
                    "shift f x 0.2 GeV; yields from data/liq_cps_<w>_F<f>vsAp_events.npz), e.g. 2,6")
    ap.add_argument("--out", default=str(HERE / "results" / "liq_cps_string_chain.json"))
    a = ap.parse_args(argv)
    res = dict(description=__doc__.split("\n\n")[0], created=dt.datetime.now().isoformat(timespec="seconds"),
               edges=dict(m_seg=M_EDGES.tolist(), pool=POOL_EDGES.tolist()), z_thresholds=[0.3, 0.5], windows={})
    for w in a.windows:
        arms = {"A′": (FILES[w]["A"], True, ("BvsAp", "A")), "B": (FILES[w]["A"], False, ("BvsAp", "C")),
                "C": (FILES[w]["C"], True, ("CvsAp", "C"))}
        res["windows"][w] = {}
        for f in [x for x in a.scan.split(",") if x]:
            if (HERE / "data" / f"liq_cps_{w}_F{f}vsAp_events.npz").exists():
                arms[f"f{f}"] = (FILES[w]["A"], float(f) * 0.2, (f"F{f}vsAp", "C"))
        if w in PP_WINDOWS:
            arms["p+p"] = None
        for lab, spec in arms.items():
            if spec is None:
                ev, ylds, n_empty = read_pp(w, a.max_events)
            else:
                pat, shift, (pair, side) = spec
                ev, n_empty = read_arm(pat, shift, a.max_events)
                ylds = hadron_yields(w, pair, side)
            s = summarize(ev, ylds)
            s["mean_yield"] = [float(np.mean([ylds[(q["job_seed"], q["local_event"])][i] for q in ev
                                              if (q["job_seed"], q["local_event"]) in ylds])) for i in range(2)]
            s["n_no_partons"] = n_empty
            res["windows"][w][lab] = s
            print(f"{w:7s} {lab:3s} {s['n_events']:6d} ev (+{n_empty} without partons)  lead pT {s['lead_pt_mean']:5.2f}"
                  f"  m_seg median {s['m_seg_median']:5.2f} GeV  (<1 GeV {s['m_seg_frac_lt1']:.2f}, <2 GeV {s['m_seg_frac_lt2']:.2f})"
                  f"  m/pT {s['m_over_pt_median']:.2f}  |dy| median {s['dy_median']:.2f}  remnant {s['frac_remnant']:.2f}"
                  f"  pool mean {s['pool_mean']:.2f} GeV  lead gluon {s['frac_lead_gluon']:.2f}\n"
                  f"{'':11s} strings {s['n_strings']:.1f}  ministrings {s['n_mini']:.1f} ({s['e_mini']:.1f} GeV),"
                  f" above z 0.3 / 0.5: {s['n_mini_z3']:.3f} / {s['n_mini_z5']:.3f}  joins (< mJoin) {s['n_join']:.1f}"
                  f"  | ch yield z>0.3 {s['mean_yield'][0]:.3f}, z>0.5 {s['mean_yield'][1]:.4f}\n"
                  f"{'':11s} hard partner {s['partner_frac']:.2f} (pT {s['partner_pt_mean'] or 0:.2f}), colour neighbour "
                  f"{s['partner_is_nb'] or 0:.2f}, same string {s['partner_same_string'] or 0:.2f}, steps "
                  f"{s['partner_steps_median'] if s['partner_steps_median'] is not None else float('nan'):.0f}; soft in cone "
                  f"{s['n_soft_cone']:.1f}, closer {s['n_soft_closer'] or 0:.1f}; neighbour pT median {s['nb_pt_median']:.2f}", flush=True)
    Path(a.out).write_text(json.dumps(res, indent=1))
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
