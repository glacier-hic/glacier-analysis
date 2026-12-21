#!/usr/bin/env python
"""MUSIC's time per stage in a run_prod_jet_single.py job, which records only each event's total:
run the job on a pseudo-terminal (so every line is written when printed) and stamp each line
with the time, then split each event at the log's markers.

    python profile_music.py run LOG -- python run_prod_jet_single.py ...
    python profile_music.py parse LOG [LOG ...] --out profile.json

Stages, per event after the first (start-up), between the markers:
  strings   the event's start (the previous event's "done in") to "running MUSIC": PythiaGun,
            3D MC-Glauber strings, MUSIC's initialization
  hydro     "running MUSIC" to "Finished at tau": the evolution with the strings' source; MUSIC
            finds its freeze-out surface during it, so the surface is in here
  handoff   to "Passing hydro surface cells": the evolution handed to JETSCAPE
  jets      to "running iSS": MATTER and LBT in the medium (grows with the event's partons)
  iss       "running iSS" to "iSS finished"
  rest      to the event's "done in": Colorless and the output
"""
import json
import re
import subprocess
import sys
import time

import numpy as np

MARKERS = [("strings", "running MUSIC ..."), ("hydro", "Finished at tau ="),
           ("handoff", "Passing hydro surface cells"), ("jets", "running iSS ..."),
           ("iss", "iSS finished."),
           ("rest", "done in")]
ANSI = re.compile(r"\x1b\[[0-9;]*m|[\x00-\x08\r]")


def run(log, cmd):
    """The command on a pseudo-terminal (macOS script(1)), each line stamped with time.time()."""
    p = subprocess.Popen(["script", "-q", "/dev/null", *cmd], stdin=subprocess.DEVNULL,
                         stdout=subprocess.PIPE, text=True, errors="replace")
    with open(log, "w") as f:
        for line in p.stdout:
            f.write(f"{time.time():.3f} {ANSI.sub('', line)}")
    return p.wait()


def parse(log):
    """Per event (the first skipped): {stage: seconds}, and the event's logged total."""
    events, cur, t_start, first = [], {}, None, True
    for line in open(log):
        m = re.match(r"(\d+\.\d+) (.*)", line)
        if not m:
            continue
        t, text = float(m.group(1)), m.group(2)
        for k, (stage, marker) in enumerate(MARKERS):
            if marker in text and stage not in cur and \
                    all(s in cur for s, _ in MARKERS[:k]) and (stage != "rest" or "prod_single: event" in text):
                cur[stage] = t
                break
        if "prod_single: event" in text and "done in" in text:
            if not first and t_start is not None and len(cur) == len(MARKERS):
                prev, e = t_start, {}
                for stage, _ in MARKERS:
                    e[stage] = cur[stage] - prev
                    prev = cur[stage]
                e["logged"] = float(re.search(r"done in ([0-9.]+)", text).group(1))
                events.append(e)
            first, cur, t_start = False, {}, t
    return events


def main():
    if len(sys.argv) > 2 and sys.argv[1] == "run":
        i = sys.argv.index("--")
        sys.exit(run(sys.argv[2], sys.argv[i + 1:]))
    if len(sys.argv) > 2 and sys.argv[1] == "parse":
        args = sys.argv[2:]
        out = args[args.index("--out") + 1]
        logs = [a for a in args if a != "--out" and a != out]
        ev = [e for log in logs for e in parse(log)]
        if not ev:
            sys.exit("no complete event in the logs")
        res = {"logs": logs, "events": len(ev),
               "stages_s_per_event": {s: float(np.mean([e[s] for e in ev])) for s, _ in MARKERS},
               "logged_s_per_event": float(np.mean([e["logged"] for e in ev]))}
        res["sum_s_per_event"] = sum(res["stages_s_per_event"].values())
        json.dump(res, open(out, "w"), indent=1)
        print(json.dumps(res, indent=1))
        return
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
