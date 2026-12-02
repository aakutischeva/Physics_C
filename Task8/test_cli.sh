#!/usr/bin/env bash
# Run from Task8 directory after building program.exe.
set -u

checks=0
failures=0

check() {
    local label="$1"
    local expected_exit="$2"
    local expected_text="$3"
    shift 3
    local output code
    if output=$(./program.exe "$@" 2>&1); then
        code=0
    else
        code=$?
    fi
    checks=$((checks + 1))
    if [[ "$code" -ne "$expected_exit" || "$output" != *"$expected_text"* ]]; then
        printf '[FAIL] %s: exit=%d, expected=%d\n%s\n' \
            "$label" "$code" "$expected_exit" "$output"
        failures=$((failures + 1))
    else
        printf '[PASS] %s\n' "$label"
    fi
}

if [[ ! -x ./program.exe ]]; then
    echo 'Build program.exe before running CLI tests.' >&2
    exit 2
fi

check 'Default run'        0 'Newton' 
check 'Bisection output'   0 'Bisection' 1e-10
check 'Iteration output'  0 'Fixed-point' 1e-10
check 'Comparison'        0 'Comparison: Newton required fewer' 1e-10
check 'Coarser accuracy'  0 'root=' 1e-6
check 'Help'              0 'Usage:' --help
check 'Zero tolerance'    2 'Usage:' 0
check 'Negative tolerance' 2 'Usage:' -1
check 'NaN tolerance'    2 'Usage:' nan
check 'Infinity tolerance' 2 'Usage:' inf
check 'Trailing garbage'  2 'Usage:' 1abc
check 'Overflow tolerance' 2 'Usage:' 1e9999
check 'Underflow tolerance' 2 'Usage:' 1e-9999
check 'Extra arguments'   2 'Usage:' 1e-6 extra
check 'Empty argument'    2 'Usage:' ''
check 'Invalid option'    2 'Usage:' --unknown

printf 'CLI checks: %d; failures: %d\n' "$checks" "$failures"
if [[ "$failures" -ne 0 ]]; then
    exit 1
fi
