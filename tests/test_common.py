"""analysis/common (GLACIER step 4(a)): the old names stay with the shared code -- oo_bias's
reading and decay level are common.decay's (DECAY_TO set through either), oo_analysis_rhic's
helpers are jetscape's, `import hstat` is common.hstat -- and the R_AA spectra with their
errors per error group and per event."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ANALYSIS = Path(__file__).resolve().parents[1] / "analysis"
for d in (ANALYSIS, ANALYSIS / "OO-RHIC", ANALYSIS / "AuAu-RHIC", ANALYSIS / "PbPb-LHC"):
    sys.path.insert(0, str(d))

from common import decay as D, stitch_rule as R  # noqa: E402,E401
import pyglacier.hadrons_h5 as H  # noqa: E402
from common import jets as J  # noqa: E402              (the jet prescriptions, GLACIER step 5)
from pyglacier import kinematics as K, stitching as S  # noqa: E402,E401


def test_old_names_are_the_shared_code():
    import auau_raa
    import hstat
    import oo_analysis_rhic as A
    import oo_bias as B
    import pbpb_raa
    from common import hstat as common_hstat
    assert hstat is common_hstat and B.H is common_hstat
    assert B.read_hadrons is D.read_hadrons and B._units is D.units
    assert B.pool_kwargs is D.pool_kwargs and B._init_worker is D._init_worker
    assert np.array_equal(B.charged_ids(), H.CHARGED_ABS)
    old = D.DECAY_TO
    try:
        B.DECAY_TO = "standard"
        assert D.DECAY_TO == "standard" and B.DECAY_TO == "standard"
        D.set_decay_to(type("A", (), {"decay_to": None})())
        assert B.DECAY_TO is None
    finally:
        D.DECAY_TO = old
    assert A._kin is K.pt_eta_phi and A._hist is K.hist_per_event and A._dphi is K.delta_phi
    assert A.subtract_negatives is J.subtract_negatives and A.stitch_pieces is S.stitch_pieces
    assert A.samples_to_units is H.mean_over_samples and A.negative_partons is J.negative_partons
    assert auau_raa.spectrum is R.spectrum and pbpb_raa.has_lead is J.has_leading_track
    for mod in (auau_raa, pbpb_raa):           # the R_AA analyses no longer load the O+O modules
        assert not hasattr(mod, "A") and not hasattr(mod, "B")


def test_spectrum_errors_per_group_and_event():
    rows = np.array([[1.0, 0.0], [2.0, 1.0], [0.5, 3.0], [1.0, 1.0]])
    raw = {"w": np.array([1.0, 2.0, 0.5, 1.0]), "rows": {"x": rows}, "keep": np.ones(4, bool),
           "gwin": np.array([0, 0, 1, 1]), "wl": [(5.0, 7.0), (7.0, 9.0)],
           "gidx": np.array([0, 0, 1, 2]), "ng": 3}
    x = raw["w"][:, None] * rows
    s, eg, ee = R.spectrum(raw, "x")
    assert np.allclose(s, x.sum(0)) and np.allclose(ee, np.sqrt((x ** 2).sum(0)))
    assert np.allclose(eg, np.sqrt((x[0] + x[1]) ** 2 + x[2] ** 2 + x[3] ** 2))
    use = R.window_use(R.entries(raw, "x"), R.entries(raw, "x"), 2)
    s2, _, _ = R.spectrum(raw, "x", use)
    assert np.allclose(s2, [x[:, 0].sum(), x[2:, 1].sum()])     # window 0 has one entry in bin 1
