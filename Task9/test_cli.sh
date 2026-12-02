#!/usr/bin/env bash
set -euo pipefail

if [[ ! -x ./program.exe ]]; then
    echo "ERROR: program.exe not found. Compile the program first." >&2
    exit 1
fi

checks=0
failures=0
pass() {
    checks=$((checks + 1))
    if ! eval "$1"; then
        echo "[FAIL] $2" >&2
        failures=$((failures + 1))
    fi
}

output="$(./program.exe)"
pass 'grep -Fq "Section 2.9:" <<<"$output"' 'header'
pass 'grep -Fq "Case A" <<<"$output"' 'first root case'
pass 'grep -Fq "Case B" <<<"$output"' 'second root case'
pass '[[ $(grep -c "analytic Jacobian" <<<"$output") -eq 2 ]]' 'two analytic results'
pass '[[ $(grep -c "numerical Jacobian" <<<"$output") -eq 2 ]]' 'two numeric results'
pass '[[ $(grep -c ": ok" <<<"$output") -eq 4 ]]' 'all four methods converged'
pass '[[ $(grep -c "iterations=" <<<"$output") -eq 4 ]]' 'all statistics printed'
pass '[[ $(grep -c "x = (" <<<"$output") -eq 4 ]]' 'all solution vectors printed'
pass 'grep -Fq "0.916354" <<<"$output"' 'second root coordinates'
pass 'grep -Fq "1.418227" <<<"$output"' 'fifth coordinate of second root'
pass 'grep -Eq "\\|F\\|_inf=[0-9.e+-]+" <<<"$output"' 'residuals displayed'

# Statistics are printed as successive analytic/numeric pairs.
pass 'awk '\''/F_calls=/ { split($0, p, "F_calls="); split(p[2], q, ","); count[++n]=q[1]+0 }
         END { exit !(n==4 && count[2]>count[1] && count[4]>count[3]) }'\'' <<<"$output"' 'analytic Jacobian uses fewer F evaluations'

help="$(./program.exe --help)"
pass 'grep -Fq "Compare analytical" <<<"$help"' 'help mode'
if ./program.exe --unknown >/dev/null 2>&1; then
    bad_status=0
else
    bad_status=$?
fi
pass '[[ $bad_status -ne 0 ]]' 'unknown argument rejected'

pass '[[ -f ./program.exe ]]' 'executable preserved'
pass '[[ $checks -eq 16 ]]' 'CLI assertion bookkeeping'

printf 'CLI checks: %d; failures: %d\n' "$checks" "$failures"
[[ "$failures" -eq 0 ]]
