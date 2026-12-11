# run_closed_loop.do -- closed-loop testbench in Questa (or ModelSim).
# Run from the repository root:
#     vsim -c -do sim/questa/run_closed_loop.do
# Optional: set the environment variable SCEN=0..4 to run one scenario
# (0 step, 1 disturbance, 2 saturation, 3 saturation without anti-windup,
# 4 live gain update). Logs go to results/rtl_<scenario>.csv; compare
# them with:  python sim/compare_csv.py

if {[file exists work]} { vdel -lib work -all }
vlib work
eval vlog -work work +incdir+rtl/include [glob rtl/*.v]
vlog -work work +incdir+rtl/include tb/dc_motor_plant.v tb/encoder_model.v tb/tb_cascaded_motor.v

set args {}
if {[info exists ::env(SCEN)]} { set args "+SCEN=$::env(SCEN)" }
transcript file sim/questa/tb_cascaded_motor.log
eval vsim -c -quiet -onfinish stop work.tb_cascaded_motor $args
run -all
quit -sim
transcript file transcript
set fh [open sim/questa/tb_cascaded_motor.log r]
set log [read $fh]
close $fh
if {[string match "*TEST PASSED*" $log]} {
    echo "CLOSED-LOOP TEST PASSED"
    quit -code 0 -f
} else {
    echo "CLOSED-LOOP TEST FAILED"
    quit -code 1 -f
}
