#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

# Compile the extended library separately, then link the programs.
gcc -std=c11 -O2 -Wall -Wextra -Wpedantic -c linal.c -o linal.o
gcc -std=c11 -O2 -Wall -Wextra -Wpedantic main.c linal.o -lm -o program.exe
gcc -std=c11 -O2 -Wall -Wextra -Wpedantic tests.c linal.o -lm -o tests.exe

./tests.exe

# Strip possible CR characters from MinGW output under Git Bash.
actual="$(./program.exe | tr -d '\r')"
expected='Gaussian elimination: x0=2 x1=3 x2=-1
Gaussian elimination (partial pivoting): x0=2 x1=3 x2=-1
Zero first pivot: basic method rejected (expected).
Zero first pivot: partial pivoting: x0=1 x1=2
Tridiagonal sweep: x0=1 x1=2 x2=3 x3=4'

if [[ "$actual" != "$expected" ]]; then
    printf '%s\n' 'FAIL: demonstration output differs from expected:' >&2
    printf '%s\n' "$actual" >&2
    exit 1
fi

printf '%s\n' 'CLI demonstration: PASS'
