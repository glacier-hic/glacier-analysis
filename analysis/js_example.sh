# analysis/js_example.sh -- sourced by the scripts that make data with js-contrib's drivers.
#
# Sets EX to js-contrib's contribs/PyJetscape/example folder: $JS_EXAMPLE, else the installed
# jetscape package's (jetscape.paths.examples_dir()).  See js_contrib_paths.py.
if [ -n "${JS_EXAMPLE:-}" ]; then
  EX=$(cd "$JS_EXAMPLE" && pwd)
else
  EX=$(python -c 'from jetscape import paths; print(paths.examples_dir())' 2>/dev/null) || {
    echo "set JS_EXAMPLE to js-contrib's contribs/PyJetscape/example (or install jetscape)" >&2
    exit 1
  }
fi
