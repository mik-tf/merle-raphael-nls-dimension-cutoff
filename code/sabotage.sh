#!/bin/bash
# usage: sabotage.sh BUILD_DIR   Each damaged copy must fail; prints one line per test.
set -eu
S=$(cd "$(dirname "$0")" && pwd); B=${1:?build dir}/sabotage; mkdir -p "$B"
F="-std=c99 -msse2 -mfpmath=sse -mno-fma -ffp-contract=off -frounding-math -fno-fast-math -fno-builtin -fexcess-precision=standard"
t() { local name=$1 file=$2 from=$3 to=$4 prog=$5; shift 5
    mkdir -p "$B/$name"; cp "$S"/*.c "$S"/ivtm.h "$B/$name/"
    FROM=$from TO=$to python3 -c 'import os,sys; p=sys.argv[1]; s=open(p).read(); a=os.environ["FROM"]; assert a in s, "pattern missing"; open(p,"w").write(s.replace(a,os.environ["TO"],1))' "$B/$name/$file"
    for o in O0 O2; do gcc $F -$o -o "$B/$name/x_$o" "$B/$name/${prog}_cert.c"
        if timeout 900 taskset -c "${CORES:-0-$(($(nproc)-1))}" "$B/$name/x_$o" "$@" > "$B/$name/$o.txt" 2>&1 && grep -q '^ *CERTIFIED' "$B/$name/$o.txt"; then echo "MISSED $name $o"; elif [ ! -s "$B/$name/$o.txt" ]; then echo "NO RESULT $name $o"; else echo "caught $name $o: $(tail -n1 "$B/$name/$o.txt" | cut -c1-110)"; fi
    done; }
t round_nearest ivtm.h '| 0x4000u); round_check' '| 0x0000u); round_check' uniform 60 2 1 516 828
t round_down    ivtm.h '| 0x4000u); round_check' '| 0x2000u); round_check' uniform 60 2 1 516 828
t flush_to_zero ivtm.h '| 0x4000u); round_check' '| 0xC000u); round_check' uniform 60 2 1 516 828
t mode_lost     uniform_cert.c 'round_check();' 'set_csr(0x1F80u); round_check();' uniform 60 2 1 516 828
t too_small_D0  ivtm.h '/* ' '/*  ' uniform 40 2 1 516 828
t d10_l2        ivtm.h '/* ' '/*  ' fem 10 2 0 1 14 1
t d12_radial    ivtm.h '/* ' '/*  ' fem 12 0 1 1 0 1
t d11_full_SP   ivtm.h '/* ' '/*  ' pos 11 1 1000000
t d13_radial_SP ivtm.h '/* ' '/*  ' pos 13 1 1000000 radial
