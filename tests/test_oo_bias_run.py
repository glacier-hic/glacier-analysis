"""oo_bias.py run launches through js-contrib's runner (jetscape.jobs.run_commands, GLACIER
step 4(d)): the jobs run nproc at a time, each with its log OUT/<sample>/run_seed<seed>.log, in
the driver's folder with OMP_NUM_THREADS, and are reported in job order, as before."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1] / "analysis"
for d in (ROOT, ROOT / "OO-RHIC"):
    sys.path.insert(0, str(d))


def test_run_reports_in_job_order(tmp_path, monkeypatch, capsys):
    pytest.importorskip("jetscape.jobs")
    import oo_bias as B
    script = ("import os, sys, time; time.sleep(float(sys.argv[1])); "
              "print(os.getcwd(), os.environ['OMP_NUM_THREADS']); sys.exit(int(sys.argv[2]))")
    todo = [("s_a", 101, 3, [sys.executable, "-c", script, "0.6", "0"]),
            ("s_b", 201, 3, [sys.executable, "-c", script, "0.0", "5"]),
            ("s_a", 102, 3, [sys.executable, "-c", script, "0.0", "0"])]
    monkeypatch.setattr(B, "OUT", tmp_path)
    monkeypatch.setattr(B, "job_list", lambda *a, **k: todo)
    drv = tmp_path / "prod_OO_isr" / "run_prod_oo_isr.py"   # no production tree needed
    drv.parent.mkdir()
    monkeypatch.setattr(B, "DRIVER", drv)
    rc = B.run(["x"], 2, False, 3)
    out = capsys.readouterr().out.splitlines()
    assert rc == 1                                           # one job failed
    assert [ln.split(":")[0] for ln in out[1:]] == ["[1/3] s_a seed 101", "[2/3] s_b seed 201",
                                                   "[3/3] s_a seed 102"]
    assert "FAILED (5)" in out[2] and out[1].endswith(" s") and ": ok," in out[1]
    log = (tmp_path / "s_a" / "run_seed101.log").read_text().split()
    assert log == [str(B.DRIVER.parent), "3"]                # the driver's folder, the threads
    assert (tmp_path / "s_b" / "run_seed201.log").exists()
