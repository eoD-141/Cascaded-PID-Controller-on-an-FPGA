# Cascaded PID Controller on an FPGA

A synthesizable, fixed-point, two-loop cascaded PID controller in Verilog-2001 for a permanent-magnet DC motor. A 1 kHz position loop drives a 10 kHz velocity loop, which drives a 20 kHz center-aligned PWM. The project includes a bit-exact Python golden model and a self-checking closed-loop testbench. That testbench runs a fixed-point motor and encoder model in the loop and matches the golden model **sample for sample**.

The reasoning behind the plant model, tuning, Q-formats and hardware trade-offs is in [docs/DESIGN_RATIONALE.md](docs/DESIGN_RATIONALE.md).

```mermaid
flowchart LR
    REGS["pid_regs<br/>Avalon-MM, shadow + commit"] -- "theta_ref, gains" --> OUT
    REGS -- "gains, V_max" --> INN
    RATE["rate_gen<br/>50 MHz, enable strobes"] -. "1 kHz / 10 kHz / 20 kHz" .-> OUT & INN & PWM
    OUT["outer pid_core<br/>position, 1 kHz<br/>clamp +-omega_max"] -- omega_ref --> INN["inner pid_core<br/>velocity, 10 kHz<br/>clamp +-V_max"]
    INN -- u --> PWM["pwm_gen<br/>20 kHz center-aligned"]
    PWM -- "PWM / duty" --> PLANT[["DC motor + encoder<br/>(testbench only)"]]
    PLANT -- "A/B" --> QD["quad_decoder<br/>x4, 8192 counts/rev"]
    QD -- "theta_meas = count << 3" --> OUT
    QD -- count --> VEL["vel_est<br/>count delta + IIR"]
    VEL -- omega_meas --> INN
```

## My role

I directed this project: I set the requirements and constraints, had final say on the design, and am responsible for the result. I required the two-loop structure, the fixed-point rules and the self-checking closed-loop testbench, and I approved the architecture plan before any code was written. I ran the code and verified the mathematics as the work was produced.

Claude wrote the code and documentation under my direction and proposed some of the design choices. I made the final call on what went in. Details are in [AI_USE.md](AI_USE.md).

## Repository layout

```
rtl/                     synthesizable Verilog-2001 (one clock, synchronous reset)
  fxp_round_sat.v        convergent rounding + symmetric saturation
  const_mult.v           shift-add constant multiplier (no DSP)
  rate_gen.v             PWM carrier, peak/valley, 1 kHz and 10 kHz strobes
  quad_decoder.v         2-FF synchronizer + x4 decoder
  vel_est.v              velocity from count differences + IIR
  pid_core.v             parameterized PID, one time-shared multiplier
  pid_regs.v             Avalon-MM register bank
  pwm_gen.v              center-aligned PWM, sign-magnitude, dead time
  cascaded_motor_top.v   top level
  include/pid_defaults.vh  generated reset gains and constants
tb/                      testbenches and behavioral plant/encoder models
sim/
  dc_motor_cascaded_pid.py golden model: plant, tuning, float vs fixed, export
  golden_fixed.py          bit-exact integer models of the RTL and plant
  fxp.py                   fixed-point helpers (rounding, saturation, hex)
  sweeps.py                word-length and anti-windup (Tt) sweeps
  check_golden.py          self-checks of the model and exported files
  compare_csv.py           RTL CSV vs golden overlay
  hex/                     generated $readmemh files (gains, plant, vectors)
  questa/                  run_unit.do, run_closed_loop.do
  run_iverilog.sh, run_lint.sh
quartus/                 Quartus Prime Lite project (resource/Fmax only)
docs/img/                plots from the golden model and the RTL comparison
results/                 golden and RTL trajectory CSVs
```

## Quick start

```bash
# 1. golden model (Python 3.10+): tuning, float vs fixed plots, all .hex files
pip install -r sim/requirements.txt
python sim/dc_motor_cascaded_pid.py          # --phase float | fixed | all
python sim/check_golden.py
python sim/sweeps.py                         # optional: word-length and Tt sweeps

# 2. unit testbenches in Questa (from the repository root)
vsim -c -do sim/questa/run_unit.do

# 3. closed-loop testbench in Questa (SCEN=0..4 runs one scenario)
vsim -c -do sim/questa/run_closed_loop.do
python sim/compare_csv.py                    # RTL vs golden, plots in docs/img

# alternative open-source flow
bash sim/run_lint.sh                          # Verilator -Wall
bash sim/run_iverilog.sh                      # Icarus Verilog unit benches

# 4. resource and Fmax report (Quartus Prime Lite, Cyclone V device support)
cd quartus && quartus_sh --flow compile cascaded_motor
```

## Plant and control design

The motor parameters come from the University of Michigan CTMS "DC Motor Position" example: J = 3.2284e-6 kg·m², b = 3.5077e-6 N·m·s, K_t = K_e = 0.0274, R = 4 Ω, L = 2.75 µH. At 12 V that gives a no-load speed of 68.4 rev/s, τ_m = 16.9 ms, τ_e = 0.69 µs and a stall current of 3 A. The electrical pole is far above any loop rate, so the inner loop controls velocity, not current.

| Loop | Rate | Controller | Gains | Design crossover | Phase margin | Gain margin |
| --- | --- | --- | --- | --- | --- | --- |
| Inner (velocity) | 10 kHz | PI, Backward Euler, back-calculation T_t = 2 ms | K_p = 0.744 V/(rev/s), K_i = 88.2 V/rev, K_d = 0 | 42.6 Hz | 72.2° | 34.3 dB |
| Outer (position) | 1 kHz | P (setpoint weight b = 1) | K_p = 31.4 (rev/s)/rev | 5.07 Hz | 85.8° | 32.3 dB |

The margins come from the frequency response. It includes the ZOH, the averaging of count differences, the velocity IIR and the 25 µs PWM reload delay. The derivative path is implemented and verified, but inner K_d is 0 by default. With 8,192 counts/rev at 10 kHz, one count per sample is 1.22 rev/s, and even K_d = 0.05·K_p·τ_m raised the steady-state voltage noise from 0.05 to 0.30 V rms in the golden model.

Golden-model results (float and fixed-point models agree within 1 encoder count):

| Scenario | Result |
| --- | --- |
| Step 0 → 1 rev | 0 % overshoot, 2 % settling 124 ms, final error ≤ 2 counts |
| Load step, 25 % of stall torque (0.0206 N·m) | peak deviation 196 counts (8.6°), back within 1 count after 175 ms |
| Step 0 → 20 rev (ω_max = 50 rev/s, V_max = 12 V) | speed peak 50.03 rev/s with back-calculation, 52.6 rev/s with anti-windup off |

## Fixed-point formats and bit growth

| Quantity | Format | Bits | Notes |
| --- | --- | --- | --- |
| θ, ω, u, r, y | Q8.16 | 24 | units rev, rev/s, V; LSB 1.53e-5 |
| θ from encoder | Q8.16 | 24 | count << 3, exact (2^16 / 2^13) |
| e, Δy, ε | Q8.16 | 25 → 24 | computed in 25 bits, symmetrically saturated |
| Coefficients | Q6.18 | 24 | range ±32, LSB 3.8e-6 |
| Product | Q14.34 | 48 | 24 × 24 fits one Cyclone V 27 × 27 DSP block |
| Accumulator | Q18.34 | 52 | 4 guard bits (2 needed for ≤ 4 terms) |
| Integrator I | Q8.34 | 42 | never rounded; clamped to ±u_max |
| Derivative state D | Q8.16 | 24 | convergent-rounded every sample |
| u | Q8.16 | 24 | round half to even, saturate, clamp to ±u_max |
| Plant (testbench) | Q16.40 | 56 | ZOH matrices at 25 µs |

Convergent rounding: `y = (x + 2^(F-1) - 1 + x[F]) >>> F`. Symmetric saturation clamps to ±(2^(W-1) − 1), so negation never wraps. `sim/fxp.py` implements the same functions, and `tb_fxp_round_sat` checks them exhaustively.

## Timing and latency (50 MHz, clock cycles)

`pid_core` issues six multiplies through one 2-stage pipelined multiplier. `u_valid` comes 11 clocks after `start`, and the core accepts a new start 13 clocks after the previous one. These offsets were measured in simulation, counted from the carrier peak that starts an outer sample:

| Event | Clock |
| --- | --- |
| `stb_outer`, outer `pid_core` start | +1 |
| outer `u_valid` (ω_ref) | +12 |
| `stb_inner` (PHASE = 16 after `stb_outer`) | +17 |
| `vel_est` valid, inner `pid_core` start (3-stage `vel_est` pipeline) | +20 |
| inner `u_valid` (u) | +31 |
| duty reload at the next carrier valley | +1250 (25 µs) |

Rates: 20 kHz carrier (2 × 1,250 clocks), 10 kHz inner loop (5,000 clocks), 1 kHz outer loop (50,000 clocks). The duty resolution is 1,250 steps (10.3 bits).

## Register map (`pid_regs`, 32-bit Avalon-MM, word addresses)

| Address | Name | Access | Meaning |
| --- | --- | --- | --- |
| 0x00 | CTRL | RW | [0] enable, [1] commit (reads 1 until applied), [2] outer aw_mode, [3] inner aw_mode, [4] clear integrators |
| 0x01 | STATUS | R/W1C | sticky [0] outer sat, [1] inner sat, [2] outer ovf, [3] inner ovf, [4] encoder error |
| 0x02 | THETA_REF | RW | position setpoint, Q8.16 rev (direct) |
| 0x03 / 0x04 | OMEGA_MAX / V_MAX | RW | output clamps, Q8.16 (shadowed) |
| 0x10–0x15 | outer c_pr, c_py, c_bi, c_ad, c_bd, c_kt | RW | Q6.18 (shadowed) |
| 0x20–0x25 | inner c_pr, c_py, c_bi, c_ad, c_bd, c_kt | RW | Q6.18 (shadowed) |
| 0x30–0x34 | θ_meas, ω_ref, ω_meas, u, encoder count | RO | live readback |
| 0x3F | ID | RO | 0x50494443 ("PIDC") |

Shadowed registers move to the active set together on the first `stb_outer` after a commit. The registers hold discrete coefficients, not K_p/K_i/K_d/N. `pid_coeffs()` in the golden model converts them, with T_f = K_d / (K_p·N):

```
c_pr = K_p·b     c_py = K_p     c_bi = K_i·h (Tustin: K_i·h/2)
c_ad = T_f/(T_f+h)   c_bd = K_d/(T_f+h)   c_kt = h/T_t   (0 when K_i = 0)
```

## Verification

| Bench | What it checks | Result (Icarus Verilog 12) |
| --- | --- | --- |
| `tb_fxp_round_sat` | exhaustive rounding/saturation (10-bit), 20,000 random at 52 → 24 bits | pass |
| `tb_rate_gen` | carrier shape, peak/valley, strobe periods, PHASE | pass |
| `tb_quad_decoder` | both directions, illegal transition, clear, counter wrap | pass |
| `tb_vel_est` | 3,000 samples bit-exact against the golden model | pass |
| `tb_pwm_gen` | 3,000 u → duty conversions bit-exact; on-time, dead time, valley-only reload | pass |
| `tb_pid_core` | 12,000 updates over six vector sets (BE, Tustin, K_d > 0, clamp, outer, random extremes), bit-exact, latency on every update | pass |
| `tb_pid_regs` | reset values, sign extension, shadow/commit timing, W1C status | pass |
| `tb_cascaded_motor` | closed loop with plant + encoder: step, load disturbance, saturation with and without anti-windup (every sample bit-exact against the golden model), live gain update, idle, invariants | see below |

Closed-loop results from `tb_cascaded_motor` (Icarus Verilog 12, all five scenarios in one run, 18 min 34 s of wall time). Every logged sample of the RTL matched the bit-exact golden model: 0 differing rows out of 3,000 (step), 3,000 (disturbance), 8,000 (saturation) and 8,000 (saturation, anti-windup off), checked by `python sim/compare_csv.py`.

| Scenario | Measured in RTL | How it was converted | Check |
| --- | --- | --- | --- |
| 1 rev step | peak θ = 65,528 (Q8.16) = 0.99988 rev, so no overshoot; final error −1 count | 65,528 / 65,536 | overshoot ≤ 2 %, \|error\| ≤ 2 counts: pass |
| Load disturbance | peak deviation 196 counts = 8.6°; final error 0 counts | 196 / 8192 × 360° | peak ≤ 250 counts, \|error\| ≤ 1: pass |
| Saturation, back-calculation on | peak ω = 3,280,000 (Q8.16) = 50.05 rev/s; final error 0 counts | 3,280,000 / 65,536 | ω_ref reaches ω_max: pass |
| Saturation, anti-windup off | peak ω = 3,461,110 (Q8.16) = 52.81 rev/s | 3,461,110 / 65,536 | peak higher than with anti-windup: pass |
| Live gain update | new gains took effect on `stb_outer` only; final error −1 count | | pass |

Plots of RTL against the golden fixed-point and float models: `docs/img/rtl_vs_golden_<scenario>.png`.

Questa (on the project PC, before the `vel_est` pipeline change): all 7 unit benches and all 5 closed-loop scenarios passed, and the CSVs matched the golden model exactly. Run `vsim -c -do sim/questa/run_unit.do` and `vsim -c -do sim/questa/run_closed_loop.do` from the repo root; each prints a one-line pass/fail summary.

## Resource utilization (Quartus Prime Lite, Cyclone V 5CSEBA6U23I7)

Compiled on the project PC with Quartus Prime Lite at commit f0ba196 (0 errors). There is no board, so every port is a virtual pin and F_max covers internal register-to-register paths only. Cyclone V I7 parts are timing-analysed with the slow 100 °C and slow −40 °C models.

| Resource | First compile (33bd1dc) | Current (f0ba196) |
| --- | --- | --- |
| ALMs | 2,252 (5 % of the device) | 2,198 |
| Registers | 2,278 | 2,315 |
| DSP blocks | 2 (one per `pid_core`) | 2 |
| Block RAM bits | 0 | 0 |

| F_max (target 50 MHz) | First compile (33bd1dc) | Current (f0ba196) |
| --- | --- | --- |
| Slow 100 °C model | 48.71 MHz (slack −0.530 ns) | 58.74 MHz (slack +2.977 ns) |
| Slow −40 °C model | 47.02 MHz (slack −1.266 ns) | 56.44 MHz (slack +2.281 ns) |

The first compile missed 50 MHz only on `cnt_prev → omega` in `vel_est`, where the count subtract, the shift-add constant multiply, the IIR filter and two saturations sat in one clock. Every other path had at least 1 ns of slack. `vel_est` now registers after the subtract and after the multiply (3 stages, +2 clocks of latency, identical results), and the design meets 50 MHz on both models. The slowest path is now the inner `pid_core` output u → `duty_pend` in `pwm_gen`.

Questa at f0ba196: all 7 unit benches and all 5 closed-loop scenarios pass, and the closed-loop CSVs still match the golden model exactly.

## Design notes and limitations

- The testbench plant sees the average bridge voltage (duty × V_bus). PWM switching ripple and dead-time distortion are not modelled.
- Back-calculation must be off (c_kt = 0) on a loop with no integral action, or the integrator builds up an offset that nothing removes. The golden model enforces this.
- Position range is ±128 rev (Q8.16). The encoder count is saturated before the shift.
- The closed-loop bench steps the plant every 25 µs on the carrier grid. This is exact because the voltage and load only change on that grid.

## Sources

- Åström and Hägglund, *Advanced PID Control*, ch. 13 "Implementation" (derivative discretizations, back-calculation): https://skoge.folk.ntnu.no/puublications_others/books/%C3%85strom-2006_Advanced%20PID%20Control/13.Implementation.pdf
- U. Michigan CTMS, DC Motor Position, System Modeling: https://ctms.engin.umich.edu/CTMS/index.php?example=MotorPosition&section=SystemModeling
- Intel, Cyclone V variable-precision DSP block (one 27 × 27 per block): https://www.intel.com/content/www/us/en/docs/programmable/683694/current/variable-precision-dsp-block.html
- Terasic DE10-Nano user manual (50 MHz clocks, 5CSEBA6U23I7): https://ftp.intel.com/Public/Pub/fpgaup/pub/Intel_Material/Boards/DE10-Nano/DE10_Nano_User_Manual.pdf
- SciPy `cont2discrete`: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.cont2discrete.html

## License

This project is released under the [MIT License](LICENSE).
