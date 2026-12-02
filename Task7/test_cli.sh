#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
checks=0
failures=0

pass() { checks=$((checks + 1)); }
fail() { checks=$((checks + 1)); failures=$((failures + 1)); printf 'FAIL: %s\n' "$1"; }
expect_success() {
    if "$@" >/dev/null 2>&1; then pass; else fail "expected success: $*"; fi
}
expect_failure() {
    if "$@" >/dev/null 2>&1; then fail "expected rejection: $*"; else pass; fi
}

expect_success ./program.exe example_points.txt "$tmp/out.dat" 101
if [ "$(wc -l < "$tmp/out.dat" | tr -d '[:space:]')" = 101 ]; then pass; else fail 'output row count'; fi
if awk 'NR==1 {if ($1 != 0 || $2 != 0) exit 1} END {if (NR != 101) exit 1}' "$tmp/out.dat"; then pass; else fail 'first output value'; fi
if awk 'END {if ($1 != 3 || $2 != 9) exit 1}' "$tmp/out.dat"; then pass; else fail 'last output value'; fi

printf '0 1\n1 3\n2 5\n' > "$tmp/line.txt"
expect_success ./program.exe "$tmp/line.txt" "$tmp/line-out.dat" 11
if awk '{expected=2*$1+1; d=$2-expected; if (d<0) d=-d; if(d>1e-12) exit 1} END {if(NR!=11) exit 1}' "$tmp/line-out.dat"; then pass; else fail 'CLI linear function'; fi

printf '0 0\n1 1\n1 2\n' > "$tmp/duplicate.txt"
expect_failure ./program.exe "$tmp/duplicate.txt" "$tmp/bad.dat" 11
printf '0 0\n2 1\n1 2\n' > "$tmp/unsorted.txt"
expect_failure ./program.exe "$tmp/unsorted.txt" "$tmp/bad.dat" 11
printf '0 0\n1 1 4\n' > "$tmp/three.txt"
expect_failure ./program.exe "$tmp/three.txt" "$tmp/bad.dat" 11
printf '0 0\n' > "$tmp/one.txt"
expect_failure ./program.exe "$tmp/one.txt" "$tmp/bad.dat" 11
printf '0 0\n1 abc\n' > "$tmp/invalid.txt"
expect_failure ./program.exe "$tmp/invalid.txt" "$tmp/bad.dat" 11
printf '0 0\n1 nan\n' > "$tmp/nan.txt"
expect_failure ./program.exe "$tmp/nan.txt" "$tmp/bad.dat" 11
printf '0 0\n1 1e400\n' > "$tmp/overflow.txt"
expect_failure ./program.exe "$tmp/overflow.txt" "$tmp/bad.dat" 11
expect_failure ./program.exe example_points.txt "$tmp/bad.dat" 1
expect_failure ./program.exe example_points.txt "$tmp/bad.dat" 3.5
expect_failure ./program.exe example_points.txt "$tmp/bad.dat" 4294967297
expect_failure ./program.exe example_points.txt "$tmp/bad.dat" -3
expect_failure ./program.exe example_points.txt "$tmp/bad.dat" 1000001
expect_failure ./program.exe example_points.txt example_points.txt 11
expect_failure ./program.exe "$tmp/missing.txt" "$tmp/bad.dat" 11
printf '0 0\n1 1\000JUNK\n' > "$tmp/nul.txt"
expect_failure ./program.exe "$tmp/nul.txt" "$tmp/bad.dat" 11
printf '0 0\n1 1' > "$tmp/no-newline.txt"
expect_success ./program.exe "$tmp/no-newline.txt" "$tmp/no-newline-out.dat" 3
printf '1 0\n1.0000000000000002 1\n' > "$tmp/ulp.txt"
expect_failure ./program.exe "$tmp/ulp.txt" "$tmp/ulp-out.dat" 3

printf 'CLI checks: %s; failures: %s\n' "$checks" "$failures"
[ "$failures" -eq 0 ]
