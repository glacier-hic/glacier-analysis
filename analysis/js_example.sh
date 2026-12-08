# analysis/js_example.sh -- sourced by the scripts that make data with js-contrib's drivers.
#
# Sets EX to the drivers' folder (js-contrib's contribs/PyJetscape/example; GLACIER's production/):
# $JS_EXAMPLE, else the installed package's (paths.production_dir() in GLACIER, paths.examples_dir()
# up to js-contrib v1.9).  See js_contrib_paths.py.
if [ -n "${JS_EXAMPLE:-}" ]; then
  EX=$(cd "$JS_EXAMPLE" && pwd)
else
  EX=$(python -c 'from pyglacier import paths; print(getattr(paths, "production_dir", paths.examples_dir)())' 2>/dev/null) || {
    echo "set JS_EXAMPLE to js-contrib's contribs/PyJetscape/example (or install jetscape)" >&2
    exit 1
  }
fi
