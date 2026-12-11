#!/usr/bin/env bash
# Quick regression with Icarus Verilog (the cloud check; Questa is the
# reference simulator: sim/questa/run_unit.do). Run from the repo root:
#     bash sim/run_iverilog.sh [bench ...]
set -u
cd "$(dirname "$0")/.."
benches=${*:-"tb_fxp_round_sat tb_rate_gen tb_quad_decoder tb_vel_est tb_pwm_gen tb_pid_core tb_pid_regs"}
fail=0
mkdir -p build
for tb in $benches; do
    if ! iverilog -g2005 -Wall -I rtl/include -o build/$tb.vvp rtl/*.v tb/$tb.v; then
        echo "COMPILE FAILED $tb"; fail=1; continue
    fi
    out=$(vvp -n build/$tb.vvp)
    echo "$out" | grep -E "TEST (PASSED|FAILED)"
    echo "$out" | grep -q "TEST PASSED" || fail=1
done
[ $fail -eq 0 ] && echo "ALL PASSED" || { echo "SOME FAILED"; exit 1; }
