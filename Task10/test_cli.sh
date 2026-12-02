#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROGRAM="$HERE/program.exe"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

checks=0
failures=0

check() {
    checks=$((checks + 1))
    if ! "$@"; then
        echo "FAIL: $*" >&2
        failures=$((failures + 1))
    fi
}

expect_fail() {
    local label="$1"; shift
    checks=$((checks + 1))
    if "$PROGRAM" "$@" >"$TMP/out.txt" 2>"$TMP/err.txt"; then
        echo "FAIL: expected rejection: $label" >&2
        failures=$((failures + 1))
    fi
}

if [[ ! -x "$PROGRAM" ]]; then
    echo "Build program.exe before running this script." >&2
    exit 1
fi

cd "$TMP"
"$PROGRAM" >out.txt 2>err.txt
check grep -q '^Wrote 41 rows to output.dat' out.txt
check test -f output.dat
check test "$(wc -l < output.dat | tr -d '[:space:]')" -eq 41
check awk 'NF != 4 { exit 1 } END { if (NR != 41) exit 1 }' output.dat
check awk 'NR==1 {if ($1!=0 || $2!=0 || $3!=0 || $4!=0) exit 1}' output.dat
check awk 'END {if ($1<1.999999 || $1>2.000001 || $4<0.49084 || $4>0.49085) exit 1}' output.dat
check awk 'END {e=$2-$4; m=$3-$4; if(e<0)e=-e; if(m<0)m=-m; if(!(m<e))exit 1}' output.dat

"$PROGRAM" 0 3 2 4 constant.dat >out.txt 2>err.txt
check test -f constant.dat
check test "$(wc -l < constant.dat | tr -d '[:space:]')" -eq 5
check awk 'NF!=4 {exit 1} {if (($2-$4>1e-12)||($4-$2>1e-12)||($3-$4>1e-12)||($4-$3>1e-12))exit 1} END{if(NR!=5)exit 1}' constant.dat
check awk 'END{if($1!=2 || $2!=6 || $3!=6 || $4!=6)exit 1}' constant.dat

"$PROGRAM" -1 0 2 3 zero.dat >out.txt 2>err.txt
check awk 'NF!=4 {exit 1} {if($2!=0||$3!=0||$4!=0)exit 1} END{if(NR!=4)exit 1}' zero.dat

"$PROGRAM" --help >out.txt 2>err.txt
check grep -q '^Usage:' err.txt

expect_fail "too few arguments" 1
expect_fail "too many arguments" 1 1 1 10 file.dat excess
expect_fail "non-numeric a" foo 1 1 10
expect_fail "non-numeric b" 1 abc 1 10
expect_fail "non-numeric x_end" 1 1 abc 10
expect_fail "NaN coefficient" NaN 1 1 10
expect_fail "infinite coefficient" inf 1 1 10
expect_fail "nonpositive interval" 1 1 0 10
expect_fail "negative interval" 1 1 -1 10
expect_fail "fractional count" 1 1 2 3.5
expect_fail "negative count" 1 1 2 -3
expect_fail "zero count" 1 1 2 0
expect_fail "count above maximum" 1 1 2 1000001
expect_fail "count wrapping unsigned" 1 1 2 4294967297
expect_fail "garbage suffix" 1 1 2 4abc
expect_fail "non-finite time" 1 1 infinity 5
expect_fail "unrepresentable input" 1e-9999 1 1 5
expect_fail "empty output name" 1 1 1 4 ""
expect_fail "missing directory" 1 1 2 10 "no_such_dir/result.dat"
expect_fail "overflow during integration" 1000 1000 100 1 over.dat
check test ! -f over.dat
expect_fail "nonrepresentable step" 1 1 5e-324 3 tiny.dat
check test ! -f tiny.dat

printf 'CLI checks: %s; failures: %s\n' "$checks" "$failures"
(( failures == 0 ))
