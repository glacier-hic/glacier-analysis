"""The R_AA analyses' input files: the jet_frag files of finished jobs, and the input glob as the
results record it."""
from __future__ import annotations

import glob
import os


def symbolic(pattern, given, env_name):
    """The input glob as recorded in the output: $<env_name>/<layout> when it came from the
    environment (pattern is then the layout that found the files), else as given with the home
    directory as ~ (no absolute local paths in shared results)."""
    if not given:
        return " + ".join(f"${env_name}/{p}" for p in pattern.split(" + "))
    home = os.path.expanduser("~")
    return "~" + pattern[len(home):] if pattern.startswith(home + os.sep) else pattern


def finished(path):
    """A finished job's file: its summary .json exists (written at the end of a job), or, without it (a
    download of the .h5 files alone), the file says complete; files without that attribute
    (refs/pythia_ref.py) count when they hold events."""
    if os.path.exists(path.replace("_hadrons_jet_frag.h5", ".json")) or os.path.exists(path.replace(".h5", ".json")):
        return True
    import h5py
    import hdf5plugin  # noqa: F401
    try:
        with h5py.File(path, "r") as h:
            c = h.attrs.get("complete")
            return bool(c) if c is not None else int(h.attrs.get("nunits_written", 0)) > 0
    except OSError:
        return False


def files(pattern):
    """Finished jobs' jet_frag files of a glob."""
    return [f for f in sorted(glob.glob(pattern)) if finished(f)]
