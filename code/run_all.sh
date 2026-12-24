#!/bin/bash
# usage: run_all.sh BUILD_DIR   (builds O0 and O2, runs every reported case two at a time, compares the outputs)
# CORES (optional) is a taskset list of processors, for example CORES=3,4; the default is all of them.
# A case whose output file is already complete is not run again, so an interrupted run can be resumed.
set -eu
S=$(cd "$(dirname "$0")" && pwd); B=${1:?build dir}; mkdir -p "$B/O0" "$B/O2"
CC=${CC:-gcc}; CORES=${CORES:-0-$(($(nproc)-1))}; export B CORES
F="-std=c99 -Wall -Wextra -msse2 -mfpmath=sse -mno-fma -ffp-contract=off -frounding-math -fno-fast-math -fno-builtin -fexcess-precision=standard"
for o in O0 O2; do for p in pos fail fem uniform; do
    $CC $F -$o -o "$B/${p}_$o" "$S/${p}_cert.c"
    # no fused, no square root, no x87 instruction in the program; no libm in the link
    if objdump -d --no-show-raw-insn "$B/${p}_$o" | cut -s -f2- | grep -E '^(rep[a-z]* )?(vfn?m(add|sub)|v?sqrt[sp][sd]|f(ld|st|add|sub|mul|div|sqrt|sin|cos|xch|ild|ist))'; then echo "FORBIDDEN INSTRUCTION in ${p}_$o"; exit 1; fi
    if ldd "$B/${p}_$o" | grep -q libm; then echo "libm in ${p}_$o"; exit 1; fi
done; done
cases() {   # name program arguments
    local d
    echo "uniform_l2 uniform 60 2 1 516 828"
    echo "uniform_l0 uniform 90 0 3 516 860"
    for d in 2 3 4 5 6 7 8 9 10; do echo "pos_d$d pos $d 1 1000"; done
    for d in 11 12; do echo "radial_pos_d$d pos $d 1 1000000 radial"; done
    for d in 13 14 15 16 17 18 19; do echo "radial_fail_d$d fem $d 0 1 1 0 1"; done
    echo "radial_fail_d20 fem 20 0 1 1 12 1"
    for d in $(seq 21 89); do echo "radial_fail_d$d fem $d 0 0 3 14 1"; done
    for d in $(seq 11 59); do echo "fem_l2_d$d fem $d 2 0 1 14 1"; done
    echo "fail_d11 fail 11 11 10 -214 100 40"
    echo "fail_d12 fail 12 11 10 -968 1000 40"
    echo "fail_d13 fail 13 11 10 -637 1000 40"
    for d in 14 15 16 17 18 19 20 21 22 23 24 25 27 28 30 31; do echo "fail_d$d fail $d 13 16 0 1 40"; done
}
run1() { local o=$1 n=$2 p=$3; shift 3; local f="$B/$o/$n.txt"
    [ -f "$f" ] && return 0
    taskset -c "$CORES" "$B/${p}_$o" "$@" > "$f.part" || true; mv "$f.part" "$f"; }
export -f run1
{ cases | sed 's/^/O2 /'; cases | sed 's/^/O0 /'; } | xargs -P2 -L1 bash -c 'run1 "$@"' _
diff -r "$B/O0" "$B/O2" && echo "O0 == O2: $(ls "$B/O2" | wc -l) outputs"
# SHA-256 of all outputs in name order, once for -O0 and once for -O2; build_record.txt holds the expected value
for o in O0 O2; do echo "-$o $(cat "$B/$o"/*.txt | sha256sum | cut -d' ' -f1)"; done
grep -L '^ *CERTIFIED' "$B"/O2/*.txt | sed 's/^/NOT CERTIFIED: /'
