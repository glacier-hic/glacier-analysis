"""A detector's jet energy resolution on the jets of a jet file (jetfile.py): a Gaussian of p_T, off unless asked for.

    from jetcorr.jetres import CMS, smear
    js = smear(f.jets("cs", e, k), CMS["PbPb"], event_key(seed, f.stem, e), k)

sigma(p_T) / p_T = sqrt(C^2 + S^2 / p_T + N^2 / p_T^2).  CMS's values are Table 1 of arXiv:1711.09738 (5.02 TeV; for
anti-k_T R = 0.3, its older background subtraction, p_T in GeV).  N is the underlying event's fluctuation.  Jets found in a
full event have it already, so CMS["PbPb"] leaves it out; CMS["PbPb_0_30_full"] is the table's row, for jets without
a background.  Only p_T (and the mass, by the same factor) changes: the direction's resolution is negligible."""
import math
from collections import namedtuple

import numpy as np

from .keys import key_uniform

JER = namedtuple("JER", "C S N", defaults=(0.0,))
CMS = {"pp": JER(0.06, 0.95), "PbPb": JER(0.06, 1.24), "PbPb_0_30_full": JER(0.06, 1.24, 6.83)}
PT, M = 1, 6                                # the columns of jetmap.JET_NAMES
_SALT = 1 << 32                             # apart from the other choices made with an event's key


def sigma(pt, jer):
    """The relative resolution at ``pt``"""
    return np.sqrt(jer.C ** 2 + jer.S ** 2 / pt + (jer.N / pt) ** 2)


def smear(jets, jer, key, sample=0):
    """The jets (n, 9), hardest first, with smeared p_T -> the same, sorted anew.  ``key``: the event's
    (keys.event_key), ``sample``: the oversample; the i-th hardest jet always gets the same random number, so
    two subtractions of one event are smeared alike."""
    if not len(jets):
        return jets
    u = [key_uniform(key, _SALT + (sample << 16) + i) for i in range(2 * len(jets))]
    g = [math.sqrt(-2 * math.log(1 - a)) * math.cos(2 * math.pi * b) for a, b in zip(u[::2], u[1::2])]
    f = np.maximum(1 + sigma(jets[:, PT], jer) * np.array(g), 0.0)
    out = np.array(jets)
    out[:, PT] *= f
    out[:, M] *= f
    return out[np.argsort(-out[:, PT], kind="stable")]
