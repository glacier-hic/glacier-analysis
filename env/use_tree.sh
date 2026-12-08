# env/use_tree.sh -- use js-analysis with an X-SCAPE source build, in its own (conda) environment.
#
#   conda activate js_fno                                   # the env the tree was built in
#   source ~/JetScape/js-analysis/env/use_tree.sh ~/JetScape/X-SCAPE [BUILD_DIR]
#
# A source build's install script installs its tree's jetscape package (editable) into the env;
# this overrides it for the current shell, with one tree's js-contrib (another tree, a glacier
# tree, a worktree): the readers and the drivers the analyses use:
#   PYTHONPATH      += <tree>/external_packages/js-contrib/contribs/{PyJetscape,FastHydro}/python
#   JS_EXAMPLE       = <tree>/external_packages/js-contrib/contribs/PyJetscape/example
#   JETSCAPE_BUILD   = BUILD_DIR, default <tree>/build_gpu
# Source it again with another tree to switch (several trees side by side: production,
# glacier, worktrees). Nothing is installed; it works in bash and zsh. The analysis packages
# come from that environment: add missing ones with conda, not pip (pip may replace the numpy
# the tree's pyjetscape_core is built against).

_jsa_tree=${1:-}
if [ -z "$_jsa_tree" ] || [ ! -d "$_jsa_tree/external_packages/js-contrib/contribs/PyJetscape" ]; then
    echo "use_tree.sh: give an X-SCAPE tree with external_packages/js-contrib, e.g." \
         "source env/use_tree.sh ~/JetScape/X-SCAPE" >&2
    unset _jsa_tree
    return 1 2>/dev/null || exit 1
fi
_jsa_tree=$(cd "$_jsa_tree" && pwd)
_jsa_jsc="$_jsa_tree/external_packages/js-contrib/contribs"

# drop the python/ folders of a tree set before, then put this tree's first
_jsa_clean=""
while IFS= read -r _jsa_p; do                    # one path per line: the same in bash and zsh
    case "$_jsa_p" in
        */external_packages/js-contrib/contribs/PyJetscape/python|*/external_packages/js-contrib/contribs/FastHydro/python) ;;
        "") ;;
        *) _jsa_clean="${_jsa_clean:+$_jsa_clean:}$_jsa_p" ;;
    esac
done <<_JSA_EOF
$(printf '%s\n' "${PYTHONPATH:-}" | tr ':' '\n')
_JSA_EOF
export PYTHONPATH="$_jsa_jsc/PyJetscape/python:$_jsa_jsc/FastHydro/python${_jsa_clean:+:$_jsa_clean}"
export JS_EXAMPLE="$_jsa_jsc/PyJetscape/example"
export JETSCAPE_BUILD="${2:-$_jsa_tree/build_gpu}"

echo "js-analysis uses $_jsa_tree"
echo "  JS_EXAMPLE      $JS_EXAMPLE"
echo "  JETSCAPE_BUILD  $JETSCAPE_BUILD"
python -c 'import jetscape; print("  jetscape        " + jetscape.__file__.rsplit("/", 2)[0]
                                  + ("" if getattr(jetscape, "HAS_CORE", False)
                                     else "  (no compiled core: build the tree first)"))' \
    || echo "use_tree.sh: jetscape does not import from that tree (activate its environment?)" >&2
unset _jsa_tree _jsa_jsc _jsa_clean _jsa_old_ifs _jsa_p
