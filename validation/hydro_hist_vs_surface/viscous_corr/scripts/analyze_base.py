# analyze.py with every hadron file read at its stored (base) decay level: works around
# pyglacier's decayer failing on a Sigma0 whose 12-bit-rounded mass is below the Lambda-gamma
# threshold (2026-12-19). Ratios between variants are unaffected.
import sys, runpy
import pyglacier.hadrons_h5 as H
_orig = H.Hadrons.from_h5.__func__
H.Hadrons.from_h5 = classmethod(lambda cls, path, units=None, decay_to="base": _orig(cls, path, units, decay_to))
script = sys.argv[1]; sys.argv = sys.argv[1:]
runpy.run_path(script, run_name="__main__")
