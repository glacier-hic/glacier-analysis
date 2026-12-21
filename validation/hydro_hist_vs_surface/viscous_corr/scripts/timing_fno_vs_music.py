#!/usr/bin/env python
"""Timing of MUSIC vs the FNO, both run from the strings, from the jobs of run_fno_vs_music.sh
(CPU defaults) and run_fno_vs_music_timing.sh (all GPU options), on the seeds both made.

The job's wall time, from the driver logs' start and exit lines (start-up included), is the
time per event of a job running beside one more, as both drivers ran their jobs; the FNO's
files add its stages (units/seconds_*), MUSIC's logs its per-event times.  Also checks that the
GPU options leave the hadrons as they were: hadrons and surface cells per event, CPU vs GPU.

    python timing_fno_vs_music.py BASE --out timing_fno_vs_music.json
      BASE holds physics.log, music/, fno/, logs/ and timing/{timing.log,music_sgpu,fno_gpu,logs}
"""
import argparse
import datetime
import glob
import json
import os
import re
import sys

import h5py
import numpy as np

CONFIGS = [  # name, driver tag, files, job logs, driver log, label
    ("music", "music", "music", "logs/music_seed{s}.log", "physics.log",
     "MUSIC, CPU defaults (--string-gpu)"),
    ("music_sgpu", "music_sgpu", "timing/music_sgpu", "timing/logs/music_sgpu_seed{s}.log",
     "timing/timing.log", "MUSIC, all GPU options (--string-gpu --surface-gpu)"),
    ("fno", "fno", "fno", "logs/fno_seed{s}.log", "physics.log",
     "FNO U400_s2 --viscous, CPU defaults (--string-gpu)"),
    ("fno_gpu", "fno_gpu", "timing/fno_gpu", "timing/logs/fno_gpu_seed{s}.log",
     "timing/timing.log", "FNO U400_s2 --viscous, all GPU options (+ --surface-gpu --viscous-gpu)"),
]
PAIRS = [("music", "music_sgpu"), ("fno", "fno_gpu")]       # CPU vs GPU: the same hadrons?


def job_walls(path, tag):
    """{seed: seconds} from a driver log: 'HH:MM:SS start' and 'HH:MM:SS <tag> seed S exit 0'
    lines; the jobs started together run from the previous group's last line to their exit."""
    t_prev = group_start = None
    walls = {}
    for line in open(path):
        m = re.match(r"(\d\d:\d\d:\d\d) (\S+)(?: seed (\d+) exit (\d+))?", line)
        if not m:
            continue
        t = datetime.datetime.strptime(m.group(1), "%H:%M:%S")
        if t_prev is not None and (t - t_prev).total_seconds() > 10:
            group_start = t_prev                    # a new group of jobs ended
        elif group_start is None:
            group_start = t
        if m.group(2) == tag and m.group(3):
            if m.group(4) != "0":
                sys.exit(f"{path}: {tag} seed {m.group(3)} exit {m.group(4)}")
            walls[int(m.group(3))] = (t - group_start).total_seconds()
        t_prev = t
    return walls


def bulk_file(d, s):
    p = glob.glob(os.path.join(d, f"*seed{s}_hadrons_bulk_bg.h5")) + \
        glob.glob(os.path.join(d, f"*seed{s:04d}_hadrons_bulk_bg.h5"))
    return p[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("base")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    B = a.base
    walls = {c[0]: job_walls(os.path.join(B, c[4]), c[1]) for c in CONFIGS}
    seeds = sorted(set.intersection(*(set(w) for w in walls.values())))
    if not seeds:
        sys.exit("no seed run in every configuration")
    res = {"seeds": seeds, "configs": {}, "gpu_vs_cpu": {}}
    per_event = {}
    for name, _, d, logs, _, label in CONFIGS:
        n_ev, stages, done, counts, cells = 0, {}, [], [], []
        for s in seeds:
            with h5py.File(bulk_file(os.path.join(B, d), s), "r") as f:
                off = f["hadrons/unit_offsets"][...]
                counts.append(np.diff(off))
                cells.append(f["units/n_cells"][...])
                n_ev += len(off) - 1
                for k in f["units"]:
                    if k.startswith("seconds_"):
                        stages.setdefault(k[8:], []).append(f["units"][k][...])
            done += [float(x) for x in re.findall(r"done in ([0-9.]+) s",
                                                    open(os.path.join(B, logs.format(s=s))).read())]
        per_event[name] = (np.concatenate(counts), np.concatenate(cells))
        w = [walls[name][s] for s in seeds]
        c = {"label": label, "events": n_ev, "jobs_side_by_side": len(seeds),
             "job_wall_s": w,
             "s_per_event": sum(w) / n_ev,
             "events_per_hour": n_ev / max(w) * 3600}
        if stages:
            c["stages_s_per_event"] = {k: float(np.concatenate(v).mean()) for k, v in stages.items()}
        if done:
            c["logged_s_per_event"] = float(np.mean(done))
        res["configs"][name] = c
    for cpu, gpu in PAIRS:
        (nc, cc), (ng, cg) = per_event[cpu], per_event[gpu]
        r = ng / nc
        res["gpu_vs_cpu"][gpu] = {
            "hadrons_per_event_ratio_min": float(r.min()), "hadrons_per_event_ratio_max": float(r.max()),
            "hadrons_total_ratio": float(ng.sum() / nc.sum()),
            "surface_cells_ratio_max_dev": float(np.abs(cg / cc - 1).max())}
    json.dump(res, open(a.out, "w"), indent=1)
    print(f"seeds {seeds}")
    for name, c in res["configs"].items():
        st = c.get("stages_s_per_event", {})
        extra = "  " + ", ".join(f"{k} {v:.2f}" for k, v in st.items()) if st else \
            f"  (logged {c.get('logged_s_per_event', float('nan')):.2f} s/event)"
        print(f"{name:11s} {c['s_per_event']:.2f} s/event, {c['events_per_hour']:.0f} events/h{extra}")
    for g, v in res["gpu_vs_cpu"].items():
        print(f"{g}: hadrons per event GPU/CPU {v['hadrons_per_event_ratio_min']:.5f}-"
              f"{v['hadrons_per_event_ratio_max']:.5f}, total {v['hadrons_total_ratio']:.6f}, "
              f"surface cells within {v['surface_cells_ratio_max_dev']:.1e}")
    print("->", a.out)


if __name__ == "__main__":
    main()
