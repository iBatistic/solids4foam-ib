#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# ============================================================
# cantileverPlateMindlinFreeEdges regression test
# Checks the deflection at the midpoint of the free tip edge, which is the
# largest value of the finite area field w on the edges of the patch right.
# A converged Kirchhoff plate finite element solution of the same problem
# gives 0.070475 m; the Mindlin-Reissner plate deflects slightly more, and
# the 50 x 50 mesh gives 0.070536 m.
# ============================================================

# Band of 0.5% either side of the Kirchhoff plate reference of 0.070475 m
W_MIN=0.07012
W_MAX=0.07083

# The value recorded on OpenFOAM.com v2606, written to eight figures. The
# coupled system is solved directly, so a round-off difference on another
# machine moves the last figures only
REF_MAX_W=0.070535536
REF_REL_TOL=1e-4

ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "cantileverPlateMindlinFreeEdges regression test"
echo "Tip midpoint deflection in [${W_MIN}, ${W_MAX}]"
echo "============================================================"
echo

prepare_case() {
    local d="$1"
    rm -rf "${d}"
    mkdir -p "${d}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${d}/"
    done
}

CHECK_ONLY=false

for arg in "$@"; do
    case "$arg" in
        --check-only|--no-run)
            CHECK_ONLY=true
            ;;
        *)
            ;;
    esac
done

if [ "$CHECK_ONLY" = false ]; then
    prepare_case "${CASE_DIR}"
    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
    echo "Skipping regression checks because the tutorial skipped in this environment"
    exit 0
fi

field_file="${CASE_DIR}/1/finite-area/w"
if [[ ! -f "${field_file}" ]]; then
    echo "FAIL: Could not find the finite area field w"
    exit 1
fi

# The largest magnitude in the nonuniform value list of the patch right
max_w=$(awk '
    BEGIN {infield=0; inlist=0; max=""}
    /^    right$/ {infield=1; next}
    infield && /^\($/ {inlist=1; next}
    infield && inlist && /^\)$/ {exit}
    infield && inlist && $1 ~ /^-?[0-9.]+([eE][-+]?[0-9]+)?$/ {
        v = ($1 < 0) ? -$1 : $1
        if (max == "" || v > max) {
            max = v
        }
    }
    END {print max}
' "${field_file}")

if [[ -z "${max_w}" ]]; then
    echo "FAIL: Could not extract the tip deflection from ${field_file}"
    exit 1
fi

failures=0

if awk "BEGIN {exit !(${max_w} >= ${W_MIN} && ${max_w} <= ${W_MAX})}"; then
    printf "PASS: Tip midpoint w = %.6g\n" "${max_w}"
else
    printf "FAIL: Tip midpoint w = %.6g\n" "${max_w}"
    failures=$((failures + 1))
fi

if awk "BEGIN {d = ${max_w} - ${REF_MAX_W}; if (d < 0) d = -d;
               exit !(d <= ${REF_REL_TOL} * ${REF_MAX_W})}"
then
    printf "PASS: Tip w matches the reference (%.8g vs %.8g)\n" \
        "${max_w}" "${REF_MAX_W}"
else
    printf "FAIL: Tip w differs from the reference (%.8g vs %.8g)\n" \
        "${max_w}" "${REF_MAX_W}"
    failures=$((failures + 1))
fi

solver_log=$(find "${CASE_DIR}" -name 'log.solids4Foam' | tail -n 1)

if [[ -n "${solver_log}" ]] \
    && grep -q "Coupled system:" "${solver_log}"
then
    echo "PASS: the coupled system was solved"
else
    echo "FAIL: the solver log shows no coupled solve"
    failures=$((failures + 1))
fi

if [ "$CHECK_ONLY" = false ]; then
    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
fi

echo
if (( failures == 0 )); then
    echo "============================================================"
    echo "Regression test PASSED"
    echo "============================================================"
    exit 0
else
    echo "============================================================"
    echo "Regression test FAILED (${failures} checks)"
    echo "============================================================"
    exit 1
fi
