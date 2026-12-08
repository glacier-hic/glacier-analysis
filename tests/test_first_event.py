"""analysis/tutorials/first_event.py on a synthetic first event (the example's two hadron files,
written with HadronH5Writer): the event record, dN_ch/deta at |eta| < 0.5 averaged over the
oversamples, and the leading anti-kT jet of the jet's hadrons, with the holes' hadrons (pstat < 0)
left out of the clustering and subtracted in the cone."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis" / "tutorials"))
pytest.importorskip("fastjet")
import first_event
from pyglacier.hadrons_h5 import HadronH5Writer


def _hadrons(pt, eta, phi, pid, pstat=None):
    pt, eta, phi = (np.asarray(v, np.float64) for v in (pt, eta, phi))
    p = np.stack([pt * np.cosh(eta), pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)], 1)
    pstat = np.zeros(len(pt), np.int32) if pstat is None else np.asarray(pstat, np.int32)
    return {"pid": np.asarray(pid, np.int32), "pstat": pstat,
            "p": p.astype(np.float32), "x": np.zeros((len(pt), 4), np.float32)}


def _write_event(out, n_mid=(30, 34, 26, 30), stem="oo_workflow", holes=False):
    """The example's files: bulk_bg with one sample per entry of ``n_mid`` (that many charged
    pions at |eta| < 0.5, plus pi0 and charged ones at larger |eta|), jet_frag with one sample:
    four charged hadrons of 5 GeV within R = 0.1 at eta 0.3 (one 20 GeV jet); with ``holes``
    also two holes' hadrons of 1.5 GeV (pstat -1), one in that cone and one far from it, and a
    hole of 6 GeV elsewhere that must not make a jet."""
    rng = np.random.default_rng(1)
    attrs = {"source_uuid": "uuid-first", "prod_seed": 7}
    record = {"pthat": 21.5, "glauber_b": 1.5, "glauber_npart": 24, "glauber_ncoll": 26}
    samples = []
    for n in n_mid:
        eta = np.concatenate([rng.uniform(-0.49, 0.49, n), rng.uniform(0.6, 2.0, 10),
                              rng.uniform(-0.4, 0.4, 5)])
        pid = np.concatenate([np.full(n, 211), np.full(10, -211), np.full(5, 111)])
        samples.append(_hadrons(np.full(len(eta), 0.5), eta, rng.uniform(-np.pi, np.pi, len(eta)),
                                pid))
    with HadronH5Writer(str(out / f"{stem}_hadrons_bulk_bg.h5"), tag="bulk_bg",
                        n_samples=len(n_mid), attrs=attrs) as w:
        w.append_unit(samples, unit=0, event=0, seed=0, **record)
    jet = _hadrons(np.full(4, 5.0), 0.3 + np.array([0, 0.02, -0.02, 0.01]),
                   1.0 + np.array([0, 0.01, -0.01, 0.02]), np.full(4, 211))
    if holes:
        hole = _hadrons([1.5, 1.5, 6.0], [0.35, -1.5, -0.8], [1.05, -2.0, 2.5], [211, -211, 211],
                        pstat=[-1, -1, -1])
        jet = {k: np.concatenate([jet[k], hole[k]]) for k in jet}
    with HadronH5Writer(str(out / f"{stem}_hadrons_jet_frag.h5"), tag="jet_frag",
                        n_samples=1, attrs=attrs) as w:
        w.append_unit([jet], unit=0, event=0, seed=0, **record)


def test_first_event(tmp_path, capsys):
    _write_event(tmp_path)
    assert first_event.main([str(tmp_path)]) == 0
    out = capsys.readouterr().out
    assert "event 0: pT-hat 21.5 GeV, b 1.50 fm, N_part 24, N_coll 26" in out
    assert "dN_ch/deta at |eta| < 0.5 = 30.0 (mean over 4 oversamples" in out
    assert "1 anti-kT R=0.4 jets above 5 GeV, leading pT 20.0 GeV at eta 0.30" in out


def test_first_event_holes(tmp_path, capsys):
    """The one-stage Au+Au example: the stem is found in the directory, the holes' hadrons are
    not clustered, and the one in the cone is subtracted (20.0 - 1.5 GeV)."""
    _write_event(tmp_path, n_mid=(30,), stem="single_jet_seed0001", holes=True)
    assert first_event.main([str(tmp_path)]) == 0
    out = capsys.readouterr().out
    assert "dN_ch/deta at |eta| < 0.5 = 30.0 (one sample)" in out
    assert ("1 anti-kT R=0.4 jets above 5 GeV, leading pT 20.0 GeV, 18.5 GeV after subtracting "
            "the holes' hadrons (3 in the event) at eta 0.30") in out


def test_first_event_missing_files(tmp_path):
    with pytest.raises(SystemExit, match="0 \\*_hadrons_jet_frag.h5 files"):
        first_event.main([str(tmp_path)])
    _write_event(tmp_path)
    (tmp_path / "oo_workflow_hadrons_bulk_bg.h5").unlink()
    with pytest.raises(SystemExit, match="not found"):
        first_event.main([str(tmp_path)])
