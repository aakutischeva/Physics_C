#!/usr/bin/env bash
# Console integration tests for Git Bash and POSIX shells.
set -u

PROJECT_DIR="$(cd "$(dirname "$0")" && pwd)"
TEMP_DIR="$(mktemp -d)" || exit 1
trap 'rm -rf "$TEMP_DIR"' EXIT
cd "$TEMP_DIR" || exit 1

checks=0
failures=0
check() {
    local name="$1"
    shift
    checks=$((checks + 1))
    if "$@"; then
        :
    else
        printf 'FAIL: %s\n' "$name" >&2
        failures=$((failures + 1))
    fi
}
run_ok() { "$PROJECT_DIR/program.exe" "$@" >/dev/null 2>&1; }
run_bad() { if run_ok "$@"; then return 1; else return 0; fi; }

check 'help command' run_ok --help
check 'default run' run_ok
check 'default output file created' test -s output.dat
check 'output has 50 steps plus initial row and nine columns' awk '
    /^#/ {next}
    {n++; if (NF!=9) bad=1}
    END {exit (bad || n!=51)}
' output.dat
check 'time starts at zero and ends at 0.2' awk '
    /^#/ {next}
    n==0 && $1!=0 {bad=1}
    {n++; t=$1}
    END {exit (bad || n!=51 || t<0.19999999 || t>0.20000001)}
' output.dat
check 'BDF2 is more accurate than BDF1 at last row' awk '
    /^#/ {next}
    {d1=$3-$5; if (d1<0) d1=-d1; d2=$4-$5; if (d2<0) d2=-d2}
    END {exit !(d1>0.001 && d2<0.0002 && d2<d1)}
' output.dat
check 'explicit Euler diverges for a small perturbation' run_ok 50 0.004 1e-12 perturbed.dat
check 'perturbed file exists' test -s perturbed.dat
check 'Euler fast mode grows while BDF methods stay stable' awk '
    /^#/ {next}
    {e=$2; if(e<0)e=-e; z=$4; if(z<0)z=-z}
    END {exit !(e>1e30 && z<1)}
' perturbed.dat
check 'one step works (BDF2 starts with BDF1)' run_ok 1 0.004 0 one.dat
check 'startup row uses BDF1' awk '
    /^#/ {next}
    {n++; if(n==2 && ($3!=$4 || $7!=$8))bad=1}
    END {exit (n!=2 || bad)}
' one.dat
check 'alternative positive step' run_ok 10 0.001 0 small.dat
check 'alternative count equals 10 steps plus initial value' awk '
    /^#/ {next} {n++} END {exit(n!=11)}
' small.dat

check 'zero steps rejected' run_bad 0
check 'negative count rejected' run_bad -1
check 'fractional count rejected' run_bad 3.5
check 'nonnumeric count rejected' run_bad abc
check 'too many steps rejected' run_bad 200001
check 'overflowing integer rejected' run_bad 4294967297
check 'zero step rejected' run_bad 10 0
check 'negative step rejected' run_bad 10 -0.004
check 'nonfinite step rejected' run_bad 10 NaN
check 'extra characters in step rejected' run_bad 10 0.004abc
check 'overflow step rejected' run_bad 10 1e309
check 'invalid delta rejected' run_bad 10 0.004 infinity
check 'NaN perturbation rejected' run_bad 10 0.004 nan
check 'too many positional arguments rejected' run_bad 10 0.004 0 a.dat extra
check 'empty file name rejected' run_bad 10 0.004 0 ''
mkdir outdir
check 'output path to a directory rejected' run_bad 10 0.004 0 outdir

printf 'CLI checks: %d; failures: %d\n' "$checks" "$failures"
if [ "$failures" -ne 0 ]; then exit 1; fi
