"""The R_AA analyses' sums over pT-hat windows (AuAu-RHIC/auau_raa.py, PbPb-LHC/pbpb_raa.py): the
collected rows ``raw`` (per event: weight ``w``, cut ``keep``, rule group ``gwin``, error group
``gidx``; windows ``wl``; observable rows ``rows[key]``), the minimum-entries stitching rule and
the weighted spectra with their errors (pyglacier.stitching.grouped_sum)."""
from __future__ import annotations

import numpy as np
from pyglacier.stitching import grouped_sum


def entries(raw, key):
    """Raw entries per rule group (window edges -> per bin): the events (in the cut) with a non-zero
    entry in the bin.  With fragmentation oversampling an event counts once (its samples are not
    independent)."""
    nz = (raw["rows"][key] != 0) & raw["keep"][:, None]
    N = np.zeros((len(raw["wl"]), nz.shape[1]))
    np.add.at(N, raw["gwin"], nz)
    return {raw["wl"][g]: N[g] for g in np.unique(raw["gwin"])}


def window_use(na, np_, nmin, on="pp"):
    """The stitching rule (oo_analysis_rhic.py's, per rule group): a group enters a bin where the p+p
    sample (on="both": also the A+A sample) has at least nmin raw entries there; a group missing in
    either is left out of both (numerator and denominator use the same windows)."""
    def ok(e):
        return (np_[e] >= nmin) & ((na[e] >= nmin) if on == "both" else True)
    return {e: ok(e) if e in na and e in np_ else np.zeros(len(v), bool) for e, v in {**na, **np_}.items()}


def spectrum(raw, key, use=None):
    """(sum, error per error group, error per event) of the weighted rows; with use, only the rule
    groups and bins it allows."""
    x = raw["w"][:, None] * raw["rows"][key]
    if use is not None:
        m = np.array([use.get(e, np.zeros(x.shape[1], bool)) for e in raw["wl"]], float)
        x = x * m[raw["gwin"]]
    return grouped_sum(x, raw["gidx"], raw["ng"])
