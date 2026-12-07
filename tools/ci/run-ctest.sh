#!/usr/bin/env bash
# Runs every registered test of a build tree and fails when any test fails, is
# skipped, or is disabled, when no test is registered, or when a required test
# is not registered. CTest itself counts a skipped test (SKIP_RETURN_CODE) as
# passed; in CI no test may be skipped, see docs/verification/README.md.
#
# Usage:
#   tools/ci/run-ctest.sh [--require NAME]... BUILD_DIR [CTEST_ARGUMENT...]
#
# --require NAME (repeatable) names a test that must be registered in the build
# tree, so that a test silently left out by the configuration is noticed.
# CTEST_ARGUMENT values are passed to ctest. The arguments -Q, --quiet, -N, and
# --show-only are rejected: they suppress the summary from which skipped tests
# are detected, or run no test at all.

set -euo pipefail

usage() {
    echo "Usage: $0 [--require NAME]... BUILD_DIR [CTEST_ARGUMENT...]" >&2
    exit 2
}

fail() {
    echo "run-ctest.sh: error: $*" >&2
    exit 1
}

required=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --require)
            [[ $# -ge 2 && -n "$2" ]] || usage
            required+=("$2")
            shift 2
            ;;
        --require=*)
            [[ -n "${1#--require=}" ]] || usage
            required+=("${1#--require=}")
            shift
            ;;
        -*)
            usage
            ;;
        *)
            break
            ;;
    esac
done
[[ $# -ge 1 ]] || usage
build_dir="$1"
shift

for argument in "$@"; do
    case "${argument}" in
        -Q | --quiet | -N | --show-only | --show-only=*)
            fail "the ctest argument ${argument} is not allowed: it hides skipped tests or runs no test"
            ;;
    esac
done

# Check the required tests against the registered ones before running anything.
if [[ ${#required[@]} -gt 0 ]]; then
    listing_status=0
    listing="$(ctest --test-dir "${build_dir}" --show-only 2>&1)" || listing_status=$?
    if [[ "${listing_status}" -ne 0 ]]; then
        echo "${listing}" >&2
        fail "ctest --show-only failed with status ${listing_status}"
    fi
    registered="$(sed -n -E 's/^ *Test +#[0-9]+: //p' <<< "${listing}")"
    missing=0
    for name in "${required[@]}"; do
        if ! grep -q -x -F -- "${name}" <<< "${registered}"; then
            echo "run-ctest.sh: error: the required test ${name} is not registered" >&2
            missing=1
        fi
    done
    [[ "${missing}" -eq 0 ]] || exit 1
    echo "run-ctest.sh: required tests are registered: ${required[*]}"
fi

log_file="$(mktemp)"
trap 'rm -f -- "${log_file}"' EXIT

status=0
ctest --test-dir "${build_dir}" --output-on-failure --no-tests=error "$@" 2>&1 \
    | tee "${log_file}" || status=$?

if [[ "${status}" -ne 0 ]]; then
    echo "run-ctest.sh: ctest failed with status ${status}" >&2
    exit "${status}"
fi

# CTest lists tests that were skipped or disabled under this heading, each with
# "(Skipped)" or "(Disabled)" after its name.
if grep -q -E '^The following tests did not run:|\((Skipped|Disabled)\)$' "${log_file}"; then
    echo "run-ctest.sh: error: tests were skipped or disabled; every test must run in CI:" >&2
    grep -E '\((Skipped|Disabled)\)$' "${log_file}" >&2 || true
    exit 1
fi

echo "run-ctest.sh: every test ran and passed"
