# run_unit.do -- compile the RTL and run every unit testbench in Questa
# (or ModelSim). Run from the repository root:
#     vsim -c -do sim/questa/run_unit.do
# Each bench prints one "TEST PASSED" or "TEST FAILED" line; this script
# prints a summary and exits with status 1 if any bench failed.

set benches {tb_fxp_round_sat tb_rate_gen tb_quad_decoder tb_vel_est tb_pwm_gen tb_pid_core tb_pid_regs}
if {[info exists ::env(BENCHES)]} { set benches $::env(BENCHES) }

if {[file exists work]} { vdel -lib work -all }
vlib work
eval vlog -work work +incdir+rtl/include [glob rtl/*.v]
eval vlog -work work +incdir+rtl/include [glob tb/tb_*.v] tb/dc_motor_plant.v tb/encoder_model.v

set failed {}
foreach tb $benches {
    transcript file sim/questa/$tb.log
    vsim -c -quiet -onfinish stop work.$tb
    run -all
    quit -sim
    transcript file transcript
    set fh [open sim/questa/$tb.log r]
    set log [read $fh]
    close $fh
    if {![string match "*TEST PASSED*" $log]} { lappend failed $tb }
}
echo "=================================================="
if {[llength $failed] == 0} {
    echo "ALL [llength $benches] UNIT BENCHES PASSED"
    quit -code 0 -f
} else {
    echo "FAILED: $failed"
    quit -code 1 -f
}
