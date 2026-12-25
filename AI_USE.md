# AI use

I directed this project. I set the requirements and constraints, had final say on the design, and I am responsible for the result.

Claude wrote the code and documentation under my direction and proposed some of the design choices. I made the final call on what went in.

## What I set

- **Architecture.** A position loop around a velocity loop, with example rates of 1 kHz and 10 kHz. I required setpoint weighting, a filtered derivative, output clamps, anti-windup and a center-aligned PWM output.
- **Hardware rules.** Signed fixed-point arithmetic with explicit bit growth, symmetric saturation and round-to-nearest. One system clock with enable strobes instead of gated or derived clocks. Gains and limits that can change at run time. Shared multiply operations to keep DSP use low.
- **Verification.** A golden reference model, and a self-checking closed-loop testbench covering a step, a load disturbance and recovery from saturation, with CSV logs to compare against the model.
- **Constraints.** Verilog for the RTL and Questa as the simulator. I have no FPGA board, so the project is verified in simulation, and Quartus is used only for resource and timing reports.
- **Process.** Nothing was built or run until I had approved the architecture plan.

## Decisions I made along the way

- **Design plan.** I approved the plan before any code was written. It fixed the Cyclone V target, the 50 MHz clock, Q8.16 signals, Q6.18 coefficients, Backward Euler discretization, the motor parameters and one multiplier per `pid_core`.
- **Outer loop speed.** I kept the position loop at about 5 Hz with Q6.18 coefficients. A faster loop needed a wider integer range, which would have cost resolution in the small integral gains.
- **Timing.** I asked for the design to be compiled and tested with Quartus and Questa on my PC. The first compile missed 50 MHz, with a worst-case F_max of 47.02 MHz. The version I merged adds pipeline stages to `vel_est` and reaches 56.44 MHz.
- **Sweeps.** I had the word-length and anti-windup choices tested with parameter sweeps, then kept Q8.16, Q6.18 and T_t = 2 ms.
- **What went in.** I merged every pull request into `main`.

## How the result is checked

I ran the code, verified the mathematics and kept checking the work as it was produced.

The RTL matches the bit-exact golden model sample for sample in the four closed-loop scenarios that have golden data. All 7 unit benches and all 5 closed-loop scenarios pass in Questa. The design has not been run on hardware. The commands to reproduce the checks are in the [README](README.md), and the engineering reasons behind the design are in [docs/DESIGN_RATIONALE.md](docs/DESIGN_RATIONALE.md).
