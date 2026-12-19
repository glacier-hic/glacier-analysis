# env/use_tree.sh -- point glacier-analysis at a GLACIER tree other than the environment's own.
#
# Not needed for the tree a js_fno environment was made from: its install script installs that
# checkout's pyglacier and glacier-contrib (editable), and pyglacier.paths finds its production/
# and external/xscape/build_gpu.  `conda activate js_fno` is all the analyses need there.  This
# script is for another tree in the same shell: a second checkout or worktree, another build
# directory, a js-contrib-era tree (v1.9).
#
#   conda activate js_fno                                   # the env the tree was built in
#   source ~/JetScape/glacier-analysis/env/use_tree.sh ~/JetScape/glacier [BUILD_DIR]   # a GLACIER checkout
#   source ~/JetScape/glacier-analysis/env/use_tree.sh ~/JetScape/X-SCAPE [BUILD_DIR]   # a js-contrib-era tree (tag v1.9)
#
# A source build's install script installs its tree's package (pyglacier, editable) into the env;
# this overrides it for the current shell, with one tree's js-contrib (another tree, a glacier
# tree, a worktree): the readers and the drivers the analyses use:
#   PYTHONPATH      += <tree>/external_packages/js-contrib/contribs/{PyJetscape,FastHydro}/python
#   JS_EXAMPLE       = <tree>/external_packages/js-contrib/contribs/PyJetscape/example
#   JETSCAPE_BUILD   = BUILD_DIR, default <tree>/build_gpu
# A GLACIER checkout (or its external/xscape) instead: the package (pyglacier, with its jetscape
# shim) and the examples from glacier's python/, FastHydro from its glacier-contrib (1.3 on:
# external/glacier-contrib; up to 1.2 in X-SCAPE's external_packages/js-contrib), X-SCAPE in
# glacier/external/xscape.
# Source it again with another tree to switch (several trees side by side: production,
# glacier, worktrees). Nothing is installed; it works in bash and zsh. The analysis packages
# come from that environment: add missing ones with conda, not pip (pip may replace the numpy
# the tree's pyjetscape_core is built against).

_jsa_tree=${1:-}
_jsa_glacier=""
if [ -n "$_jsa_tree" ] && [ -f "$_jsa_tree/glacier.lock.toml" ]; then           # a glacier checkout
    _jsa_glacier=$(cd "$_jsa_tree" && pwd); _jsa_tree="$_jsa_glacier/external/xscape"
elif [ -n "$_jsa_tree" ] && [ -f "$_jsa_tree/../../glacier.lock.toml" ]; then  # its external/xscape
    _jsa_glacier=$(cd "$_jsa_tree/../.." && pwd)
fi
# the contribs: a glacier checkout's external/glacier-contrib (GLACIER 1.3 on), else the tree's
# external_packages/js-contrib (GLACIER up to 1.2, js-contrib-era trees)
_jsa_jsc=""
if [ -n "$_jsa_glacier" ] && [ -d "$_jsa_glacier/external/glacier-contrib/contribs" ]; then
    _jsa_jsc="$_jsa_glacier/external/glacier-contrib/contribs"
elif [ -n "$_jsa_tree" ] && [ -d "$_jsa_tree/external_packages/js-contrib/contribs" ]; then
    _jsa_jsc=$(cd "$_jsa_tree/external_packages/js-contrib/contribs" && pwd)
fi
if [ -z "$_jsa_tree" ] || [ ! -d "$_jsa_tree" ] || [ -z "$_jsa_jsc" ]; then
    echo "use_tree.sh: give a glacier checkout (with tools/glacier fetch run), or an X-SCAPE tree" \
         "with external_packages/js-contrib, e.g. source env/use_tree.sh ~/glacier" >&2
    unset _jsa_tree _jsa_glacier _jsa_jsc
    return 1 2>/dev/null || exit 1
fi
_jsa_tree=$(cd "$_jsa_tree" && pwd)
if [ -n "$_jsa_glacier" ]; then                    # GLACIER: python/python (step 5), or python/
    _jsa_pkg="$_jsa_glacier/python/python"; [ -d "$_jsa_pkg/pyglacier" ] || _jsa_pkg="$_jsa_glacier/python"
    _jsa_example="$_jsa_glacier/python/example"; [ -d "$_jsa_example" ] || _jsa_example="$_jsa_glacier/production"
else
    _jsa_pkg="$_jsa_jsc/PyJetscape/python"; _jsa_example="$_jsa_jsc/PyJetscape/example"
fi

# drop the python/ folders of a tree set before, then put this tree's first
_jsa_clean=""
while IFS= read -r _jsa_p; do                    # one path per line: the same in bash and zsh
    case "$_jsa_p" in
        */external_packages/js-contrib/contribs/PyJetscape/python|*/external_packages/js-contrib/contribs/FastHydro/python) ;;
        */external/glacier-contrib/contribs/FastHydro/python) ;;
        "$_jsa_pkg"|*/python/python|*/glacier/python) ;;    # a glacier tree's package, set before
        "") ;;
        *) _jsa_clean="${_jsa_clean:+$_jsa_clean:}$_jsa_p" ;;
    esac
done <<_JSA_EOF
$(printf '%s\n' "${PYTHONPATH:-}" | tr ':' '\n')
_JSA_EOF
export PYTHONPATH="$_jsa_pkg:$_jsa_jsc/FastHydro/python${_jsa_clean:+:$_jsa_clean}"
export JS_EXAMPLE="$_jsa_example"
export JETSCAPE_BUILD="${2:-$_jsa_tree/build_gpu}"

echo "glacier-analysis uses $_jsa_tree"
echo "  JS_EXAMPLE      $JS_EXAMPLE"
echo "  JETSCAPE_BUILD  $JETSCAPE_BUILD"
python -c 'import pyglacier; print("  pyglacier       " + pyglacier.__file__.rsplit("/", 2)[0]
                                  + ("" if getattr(pyglacier, "HAS_CORE", False)
                                     else "  (no compiled core: build the tree first)"))' \
    || echo "use_tree.sh: pyglacier does not import from that tree (activate the environment it was built in?)" >&2
unset _jsa_tree _jsa_jsc _jsa_clean _jsa_old_ifs _jsa_p _jsa_glacier _jsa_pkg _jsa_example
