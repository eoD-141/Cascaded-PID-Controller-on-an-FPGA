# Design Rationale

This document explains why the controller is built the way it is. Every number below comes from the code in this repository or from running it: `sim/dc_motor_cascaded_pid.py`, `sim/golden_fixed.py`, `sim/fxp.py`, the RTL in `rtl/`, the benches in `tb/`, and the Quartus project in `quartus/`. Values printed by the golden model are quoted from `python sim/dc_motor_cascaded_pid.py --phase all`. Values marked *(derived)* are calculated in the text, with the arithmetic shown. Synthesis and Questa results are the ones recorded in [`README.md`](../README.md).

---

## 1. Physical system model

### 1.1 Plant, states and constants

The plant is a permanent-magnet DC motor. The parameters are the `Motor` dataclass in `sim/dc_motor_cascaded_pid.py`, taken from the U. Michigan CTMS "DC Motor Position" example:

| Symbol | Identifier | Value |
| --- | --- | --- |
| $J$ | `Motor.J` | `3.2284e-6` kg·m² |
| $b$ | `Motor.b` | `3.5077e-6` N·m·s |
| $K_t$ | `Motor.Kt` | `0.0274` N·m/A |
| $K_e$ | `Motor.Ke` | `0.0274` V/(rad/s) |
| $R$ | `Motor.R` | `4.0` Ω |
| $L$ | `Motor.L` | `2.75e-6` H |
| $V_{bus}$ | `Design.v_max` | `12.0` V |

The controller works in turn-based units (rev, rev/s, V) so that the encoder maps to Q8.16 by a pure shift (Section 3, ADR-1). `plant_ss()` therefore uses

$$
x = \begin{bmatrix} i \\ \omega \\ \theta \end{bmatrix}
\quad [\mathrm{A},\ \mathrm{rev/s},\ \mathrm{rev}],
\qquad
w = \begin{bmatrix} V \\ T_L \end{bmatrix}
\quad [\mathrm{V},\ \mathrm{N\,m}]
$$

and the factor $2\pi$ appears wherever $K_t$, $K_e$ or $T_L$ meet $\omega$ in rev/s:

$$
\begin{aligned}
\frac{di}{dt} &= -\frac{R}{L}\,i - \frac{2\pi K_e}{L}\,\omega + \frac{1}{L}\,V \\
\frac{d\omega}{dt} &= \frac{K_t}{2\pi J}\,i - \frac{b}{J}\,\omega - \frac{1}{2\pi J}\,T_L \\
\frac{d\theta}{dt} &= \omega
\end{aligned}
$$

This model is linear time-invariant, so there is no operating point and no Jacobian linearization step: $A$ and $B$ are exact. The only nonlinearities in the loop are the deliberate ones (output clamps, saturating arithmetic) and the quantizers (encoder, PWM, fixed-point rounding). Coulomb friction, PWM ripple and dead-time distortion are not modelled (README, "Design notes and limitations").

With the CTMS numbers, `plant_ss()` gives:

$$
A = \begin{bmatrix}
-1.4545\times10^{6} & -6.2603\times10^{4} & 0 \\
1.3508\times10^{3} & -1.0865 & 0 \\
0 & 1 & 0
\end{bmatrix},
\quad
B = \begin{bmatrix}
3.6364\times10^{5} & 0 \\
0 & -4.9298\times10^{4} \\
0 & 0
\end{bmatrix},
\quad C = I_3,\ D = 0_{3\times2}
$$

The eigenvalues of $A$ are $0$, $-59.23$ rad/s and $-1.4545\times10^{6}$ rad/s.

`plant_constants()` reduces this to the numbers the tuning uses (printed by the golden model):

| Quantity | Expression | Value |
| --- | --- | --- |
| No-load speed | $V K_t / (K_t K_e + R b) / 2\pi$ | 68.42 rev/s |
| Mechanical time constant | $\tau_m = J R / (K_t K_e + R b)$ | 16.885 ms |
| Electrical time constant | $\tau_e = L / R$ | 0.6875 µs |
| Stall current / torque | $V/R$, $K_t V/R$ | 3 A, 0.0822 N·m |
| Velocity gain | $K_\omega = K_t / \big(2\pi (K_t K_e + R b)\big)$ | 5.702 (rev/s)/V |

Because $\tau_e$ is about 24,600 times shorter than $\tau_m$ *(derived: 1.4545e6 / 59.23)*, the electrical pole sits far above every loop rate. So the inner loop controls velocity through a first-order model, not current:

$$
G_\omega(s) = \frac{\Omega(s)}{V(s)} \approx \frac{K_\omega}{\tau_m s + 1}
$$

### 1.2 Discretization

There are two different discretizations, and they serve different purposes.

**Plant, for simulation (`plant_zoh()`).** The plant is discretized with an exact zero-order hold (`scipy.signal.cont2discrete(..., method="zoh")`) at

$$
h_p = \texttt{Timing.t\_load} = \frac{1}{2 f_{pwm}} = 25\ \mu\mathrm{s}
$$

$$
A_d = e^{A h_p},\qquad B_d = \int_0^{h_p} e^{A\tau}\,d\tau\; B
$$

$$
A_d = \begin{bmatrix}
-3.9915\times10^{-5} & -4.2980\times10^{-2} & 0 \\
9.2736\times10^{-4} & 0.99856036 & 0 \\
2.2563\times10^{-8} & 2.4982\times10^{-5} & 1
\end{bmatrix}
$$

Its eigenvalues are $1$, $0.998520$ and $\approx 1.6\times10^{-16}$. The ZOH is exact here, not an approximation. The bridge voltage only changes at carrier valleys, the load torque only changes on the same grid, and `simulate()` and `simulate_fixed()` step the plant 4 times per inner sample (`sub = h_in / h_p`). So the discrete trajectory equals the continuous one at every 25 µs grid point. The step size does not need to resolve $\tau_e$ either: the electrical mode just collapses to $e^{-h_p/\tau_e} \approx 1.6\times10^{-16}$ in one step (see ADR-5 for why this matters).

**Controller (`pid_coeffs()`).** The PID itself is formulated directly in discrete time: Backward Euler (or Tustin) integral, backward-difference filtered derivative. See Section 2.

### 1.3 Sample rates

All rates come from `Timing` and from `rate_gen.v`:

| Rate | Identifier | Value | Clocks at 50 MHz |
| --- | --- | --- | --- |
| System clock | `Timing.f_clk`, SDC `-period 20.000` | 50 MHz | 1 |
| PWM carrier | `Timing.f_pwm`, `HALF = 1250` | 20 kHz | 2,500 |
| Inner (velocity) loop | `Timing.f_inner`, `INNER_DIV = 2` | 10 kHz ($h_{in}$ = 100 µs) | 5,000 |
| Outer (position) loop | `Timing.f_outer`, `OUTER_DIV = 10` | 1 kHz ($h_{out}$ = 1 ms) | 50,000 |

Here is how the rates relate to the dynamics (crossovers from `loop_margins()`):

- **Inner loop:** crossover 42.61 Hz at 10 kHz, a ratio of about 235. The mechanical pole is at $59.23 / 2\pi = 9.43$ Hz. Sampling-related phase lag at crossover is small. The ZOH ($h/2$), the count-difference averaging ($h/2$) and the 25 µs duty reload together form a 125 µs delay, which costs $360° \times 42.61 \times 125\times10^{-6} = 1.92°$ *(derived)*. The `vel_est` IIR adds 4.59° *(derived from $a/(1-(1-a)z^{-1})$ with $a = 2^{-2}$ at 42.61 Hz)*.
- **Outer loop:** crossover 5.07 Hz at 1 kHz, a ratio of about 197. The inner closed loop is roughly 8 times faster (`ratio = 8.0` in `design_gains()`), so the outer loop sees it as nearly unity gain.

A faster rate is not free in this design. The inner bandwidth is limited by **encoder quantization**, not by the sample rate (docstring of `design_gains()`). One count per inner sample equals

$$
\Delta\omega_{1\,\mathrm{count}} = \frac{f_{inner}}{\mathrm{cpr}} = \frac{10\,000}{8192} = 1.2207\ \mathrm{rev/s}
$$

and $K_{p,i}$ turns that into $0.744 \times 1.2207 = 0.909$ V of proportional action before the IIR (printed by the golden model). Doubling $f_{inner}$ would double that quantization step. 10 kHz keeps the delay contribution under 2° and keeps `K_CNT` an exact integer: $10\,000/8192 \times 2^{16} = 80\,000$ (asserted in `fixed_config()`).

---

## 2. Control law and tuning

### 2.1 Discrete-time control law (`pid_core.v`, `PidFixed`, `PidFloat`)

Both loops use the same `pid_core`. Per update $k$, with reference $r$, measurement $y$ and sample period $h$:

$$
\begin{aligned}
e[k] &= r[k] - y[k] \\
P[k] &= c_{pr}\,r[k] - c_{py}\,y[k] \\
D[k] &= c_{ad}\,D[k-1] - c_{bd}\,\big(y[k] - y[k-1]\big) \\
I^-[k] &= I[k-1] + c_{bi}\,\varepsilon[k],\qquad
\varepsilon[k] = \begin{cases} e[k] & \text{BE (default, } \texttt{I\_TUSTIN = 0}\text{)} \\ e[k] + e[k-1] & \text{Tustin} \end{cases} \\
v[k] &= P[k] + I^-[k] + D[k] \\
u[k] &= \mathrm{clamp}\big(\mathrm{sat}_W(\mathrm{round}(v[k])),\ \pm u_{max}\big) \\
I[k] &= \mathrm{clamp}\big(I^-[k] + c_{kt}\,\mathrm{sat}_W(u[k] - v[k]),\ \pm u_{max}\big) && \texttt{aw\_mode = 0} \\
I[k] &= \begin{cases} I[k-1] & \text{sat and } \mathrm{sign}(e) = \mathrm{sign}(v) \\ I^-[k] & \text{otherwise}\end{cases} && \texttt{aw\_mode = 1}
\end{aligned}
$$

`pid_coeffs()` maps the continuous parallel-form gains $(K_p, K_i, K_d, N, b, T_t)$ to the six register coefficients:

$$
c_{pr} = K_p b,\quad c_{py} = K_p,\quad c_{bi} = K_i h\ (\text{Tustin: } K_i h/2),
$$

$$
T_f = \frac{K_d}{K_p N},\quad c_{ad} = \frac{T_f}{T_f + h},\quad c_{bd} = \frac{K_d}{T_f + h},\quad
c_{kt} = \begin{cases} h/T_t & K_i > 0 \text{ and back-calculation} \\ 0 & \text{otherwise} \end{cases}
$$

Three structural choices follow Åström and Hägglund, *Advanced PID Control*, ch. 13:

- **Derivative on the measurement only.** A setpoint step never kicks the derivative.
- **Backward-difference derivative filter.** $0 \le c_{ad} < 1$ for every $T_f \ge 0$, so the D state is stable for any gain the register bank accepts.
- **Setpoint weight $b$ on P only.** $b = 1$ by default, so $c_{pr} = c_{py}$.

### 2.2 Inner velocity loop: PI, $f_c$ = 40 Hz, $T_i = \tau_m/2$

`design_gains(fc_inner=40.0, ti_frac=0.5, tt_inner=2e-3, kd_inner_frac=0.0)`:

$$
K_{p,i} = \frac{\omega_{c,i}\,\tau_m}{K_\omega} = \frac{2\pi \cdot 40 \cdot 0.016885}{5.702} = 0.7442\ \mathrm{V/(rev/s)}
$$

$$
T_i = 0.5\,\tau_m = 8.443\ \mathrm{ms},\qquad K_{i,i} = \frac{K_{p,i}}{T_i} = 88.15\ \mathrm{V/rev}
$$

**Why $K_p = \omega_c \tau_m / K_\omega$.** Above the mechanical pole, $|G_\omega(j\omega)| \approx K_\omega/(\tau_m\omega)$, so this $K_p$ places the proportional-only crossover at $\omega_{c,i}$. The integral zero at $1/T_i = 2/\tau_m$ (18.85 Hz) adds a factor $|1 + 1/(j\omega T_i)|$, which is 1.068 at 42.6 Hz. That is why `loop_margins()` reports a crossover of 42.61 Hz, not 40 Hz *(derived check: $251.3/267.7 \times 1.068 \times 0.996 \approx 1.00$, where the last factor is the IIR magnitude)*.

**Why $T_i = \tau_m/2$ and not $T_i = \tau_m$.** `ti_frac = 1` makes the PI zero cancel the motor pole, and the `--ti-frac` option exists to try it. The design avoids cancellation because of load disturbances. With $T_i = \tau_m$, the loop gain becomes $L = \omega_c/s$, but the load-torque path still holds the open-loop pole:

$$
\frac{\Omega}{T_L} = \frac{G_d(s)}{1+L(s)} = \frac{K_d}{\tau_m s + 1}\cdot\frac{s}{s+\omega_c}
$$

So torque disturbances would decay with the slow $\tau_m$ = 16.9 ms mode *(derived)*. Moving the zero to $2/\tau_m$ trades some phase margin for a faster integral (72.2° PM remains).

**Why $K_{d,i} = 0$.** The derivative path is fully implemented and verified (`pidvec_inner_kd_bc`, `pidvec_inner_kd_tustin`, both at $K_d = 0.1\,K_p\tau_m$, $N = 10$). It stays at 0 in `pid_defaults.vh` because a 1.22 rev/s quantization step per sample makes a velocity derivative mostly noise. README records that even $K_d = 0.05\,K_p\tau_m$ raised the steady-state voltage noise in the golden model from 0.05 to 0.30 V rms, about 6 times.

**Anti-windup time constant `Tt = 2e-3`.** If no $T_t$ is given, `pid_coeffs()` falls back to $T_t = T_i$ (8.44 ms) for a PI. The design uses $T_t$ = 2 ms, about $T_i/4$, so the integrator is pulled back about 4 times faster than the fallback. Then $c_{kt} = h/T_t = 10^{-4}/2\times10^{-3} = 0.05$. Results from the 0 → 20 rev saturation scenario (float model, `run_float()`):

| `aw_mode` | Peak $\lvert I\rvert$ | Time saturated | Peak $\omega$ |
| --- | --- | --- | --- |
| `backcalc` ($T_t$ = 2 ms) | 10.72 V | 12.8 ms | 50.03 rev/s |
| `clamp` | 8.80 V | 12.1 ms | 50.03 rev/s |
| `off` | 12.00 V (hits the $\pm u_{max}$ integrator clamp) | 22.7 ms | 52.62 rev/s |

Back-calculation at 2 ms removes the windup overshoot ($\omega_{max}$ = 50 rev/s is honoured to within 0.07 %) and cuts the time spent saturated from 22.7 ms to 12.8 ms compared with no anti-windup.

*$T_t$ sweep.* `python sim/sweeps.py --study tt` runs the bit-exact model for 18 values of $T_t$ from 0.1 to 100 ms, plus `clamp` and `off`. All numbers are in `results/sweep_tt.csv`. The step is 0 → 20 rev. The reversal commands 0 rev while the motor is moving at 50 rev/s. "Time to 50" is the time until the speed stays within 2 % of the limit.

![Peak speed and settling against Tt](img/sweep_tt.png)

| $T_t$ | Peak $\omega$, step | Time to 50, step | Peak $\omega$, reversal | Time to 50, reversal |
| --- | --- | --- | --- | --- |
| 0.1 ms | 50.03 rev/s | 27.8 ms | 50.03 rev/s | 37.1 ms |
| **2 ms (used)** | **50.04 rev/s** | **27.3 ms** | **50.03 rev/s** | **36.6 ms** |
| 4 ms | 50.10 rev/s | 25.1 ms | 50.07 rev/s | 34.9 ms |
| 6 ms | 50.55 rev/s | 22.3 ms | 50.45 rev/s | 31.8 ms |
| 8.443 ms ($T_i$, the fallback) | 51.85 rev/s | 36.0 ms | 52.13 rev/s | 46.3 ms |
| ≥ 12 ms | 52.62 rev/s | 38.7 ms | 52.62 rev/s | 47.9 ms |
| `clamp` | 50.03 rev/s | 27.8 ms | 50.03 rev/s | 37.2 ms |
| `off` | 52.62 rev/s | 38.7 ms | 52.62 rev/s | 47.9 ms |

- **2 ms is a safe choice, not the fastest one.** Everything up to 4 ms keeps the overshoot at or below 0.2 %. Of the values tested, 6 ms reaches the speed limit soonest, 5.0 ms earlier than 2 ms, but with 1.1 % overshoot, and at 7 ms the overshoot already leaves the 2 % band. 4 ms gains 2.2 ms with 0.2 % overshoot.
- **It barely matters for position.** The 2 % position settling time of the 20 rev step is between 417.2 and 418.5 ms for every setting, because most of that time is the slew at the speed limit.
- **From 12 ms up, back-calculation does nothing useful.** The integrator reaches its ±12 V clamp first, and the results match `off`.
- **Anti-windup does not help every case.** With the load at 1.2 times stall torque for 50 ms while holding position, recovery to within 0.01 rev takes 131.8 ms at 2 ms and 122.0 ms with anti-windup off, because the wound-up integrator pushes back towards the target. Neither overshoots.

I kept 2 ms after the sweep, because respecting the speed limit matters more here than a few milliseconds of acceleration. $T_t$ only sets `c_kt`, a runtime register, so it can be changed without recompiling. In RTL, only the 2 ms and `off` cases of the step have been simulated; the other points are golden model only.

Resulting coefficients (Q6.18, `rtl/include/pid_defaults.vh`):

| Coefficient | Float | Q6.18 integer | Quantized value |
| --- | --- | --- | --- |
| `DEF_IN_C_PR`, `DEF_IN_C_PY` | 0.744246 | 195100 | 0.744247 |
| `DEF_IN_C_BI` | 0.0088154 | 2311 | 0.0088158 |
| `DEF_IN_C_AD`, `DEF_IN_C_BD` | 0 | 0 | 0 |
| `DEF_IN_C_KT` | 0.05 | 13107 | 0.0499992 |
| `DEF_V_MAX` (Q8.16) | 12 V | 786432 | 12 V |

### 2.3 Outer position loop: P, $f_c$ = 5 Hz

The closed inner loop is about 1 at the outer crossover, and position is the integral of velocity, so the outer plant is $1/s$ and a pure P controller crosses over at $\omega_{c,o} = K_{p,o}$:

$$
K_{p,o} = \omega_{c,o} = \frac{\omega_{c,i}}{\texttt{ratio}} = \frac{2\pi \cdot 40}{8} = 31.416\ \mathrm{(rev/s)/rev}
$$

No integral is needed because the plant already contains one. `loop_margins()` gives a crossover of 5.07 Hz, 85.8° PM and 32.3 dB GM. The output clamp is `omega_max = 50.0` rev/s (`DEF_OMEGA_MAX = 3276800`). That stays below the 68.4 rev/s no-load speed, so the inner loop keeps voltage headroom at the commanded top speed.

$K_i = 0$ forces $c_{kt} = 0$ (`pid_coeffs()`). With no integrator, back-calculation would build up a constant offset in $I$ that nothing ever removes. This is a correctness rule, not a tuning choice. README lists it under limitations.

$K_{p,o} = 31.416$ is 98.2 % of the Q6.18 full scale $(2^{23}-1)/2^{18} = 31.999996$ *(derived)*. See ADR-1.

### 2.4 Achieved performance (golden model, matched by the RTL)

| Scenario | Result |
| --- | --- |
| Step 0 → 1 rev | 0 % overshoot, 2 % settling 123.5 ms, final error 2 counts |
| Load step 0.0206 N·m (25 % stall) | Peak 196 counts (8.61°), within 1 count after 175–177 ms (fixed / float) |
| Step 0 → 20 rev | Peak $\omega$ 50.03 rev/s with back-calculation, 52.62 rev/s with anti-windup off |

---

## 3. Architectural Decision Records

### ADR-1: Q-formats and bit growth

**Context.** The design needs one signal format for position (±20 rev in the saturation test), velocity (±68 rev/s), voltage (±12 V) and the error terms, plus a coefficient format that holds both $K_{p,o} = 31.4$ and $c_{bi} = 0.0088$. All of this had to fit the 27 × 27 multiplier mode of a Cyclone V DSP block (Intel Cyclone V variable-precision DSP documentation, linked in the README).

**Alternatives.**
- Mixed units (rad, rad/s). Rejected: the encoder would map to Q8.16 through a non-power-of-two constant.
- A wider coefficient integer part (Q7.17) to get headroom above $K_{p,o}$. It would halve coefficient resolution: `c_bi` would drop to about 1,155 LSB *(derived)*.
- Lowering the outer crossover to keep $K_{p,o}$ away from the limit.

**Decision and trade-off.** The formats are module parameters (`Q_INT`, `Q_FRAC`, `C_INT`, `C_FRAC`, `GUARD` in `pid_core.v`, `cascaded_motor_top.v` and `golden_fixed.Fmt`):

| Quantity | Format | Width | Rationale |
| --- | --- | --- | --- |
| $\theta, \omega, u, r, y$ | Q8.16 | `W = 24` | ±128 range covers every signal; LSB $1.53\times10^{-5}$. In rev units, $\theta$ = `count << 3` is exact ($2^{16}/2^{13}$, `CPR_LOG2 = 13`) |
| $e, \Delta y, \varepsilon$ | Q8.16 | 25 → 24 | Computed in `W+1` bits, then saturated by `fxp_round_sat` |
| Coefficients | Q6.18 | `CW = 24` | ±32 range, LSB $3.8\times10^{-6}$; 24 × 24 fits one 27 × 27 DSP |
| Product | Q14.34 | `PROD_W = 48` | Exact, never rounded |
| Accumulator | Q18.34 | `ACC_W = 52` | `GUARD = 4` |
| Integrator $I$ | Q8.34 | `I_W = 42` | Full 34 fraction bits kept; clamped to $\pm u_{max}$ |
| D state | Q8.16 | 24 | Convergent-rounded each update |
| Testbench plant | Q16.40 | `PW = 56` | See ADR-5 |

*Bit-growth check (derived).* With symmetric saturation, every operand satisfies $|x| \le 2^{23}-1$, so every product is below $2^{46}$. $v = (p_1 - p_2) + (I + p_5) + (p_3 - p_4)$ (`p1`…`p5` in `PidFixed.step()`) is the sum of five products plus $I$ (at most $u_{max} \cdot 2^{18} < 2^{41}$). That gives $|v| < 5\cdot2^{46} + 2^{41} < 2^{49}$, which fits in 50 signed bits. `ACC_W = 52` leaves 2 more bits. Overflow is still detected: `v_sum` is formed in `ACC_W+2` bits, `u_vsat` saturates it, and `ovf` is a sticky output reported in STATUS. The `pidvec_random_extreme` set (2,000 updates with full-scale random coefficients and inputs, 1,946 of them saturated) reports `ovf=False`.

*Why the integrator keeps Q.34 (derived).* `c_bi` is only 2,311 LSB. If $I$ were rounded to Q.16 after every update, any increment below half an output LSB ($2^{-17}$ V) would be lost. That would create an integrator dead zone of $2^{-17}/0.0088158 = 8.65\times10^{-4}$ rev/s, about 57 Q8.16 LSB of velocity error. Keeping the full product precision in `I_st` removes the dead zone and costs 18 extra flip-flops per core.

*Trade-off accepted.* $K_{p,o}$ uses 98.2 % of the Q6.18 range, so the outer crossover cannot be raised above about 5.09 Hz *(derived: 32/(2π))* without changing `C_INT`. I kept Q6.18 and the 5 Hz design. `quantize_coeffs()` warns on any coefficient that overflows, or quantizes with more than 0.1 % relative error, so retuning cannot silently clip a gain.

*Word-length sweep.* `python sim/sweeps.py --study word` reruns the bit-exact model at other widths and compares each one with the same model at Q8.32 / Q6.40, so encoder and PWM quantization are identical on both sides. All numbers are in `results/sweep_wordlength.csv`. "Error in $u$" feeds the recorded encoder counts to both controllers open loop and takes the largest difference over the step, disturbance and saturation scenarios. For scale, one PWM step is 12 V / 1250 = 9.6 mV.

![Error in u against fraction bits](img/sweep_wordlength.png)

| Signals | Coefficients | Error in $u$ | Closed-loop count difference | What it shows |
| --- | --- | --- | --- | --- |
| Q8.12 | Q6.18 | 62 mV | 2 | Below 13 bits the 1/8192 rev encoder count no longer fits |
| Q8.13 | Q6.18 | 0.54 mV | 1 | Smallest signal fraction under one PWM step |
| Q8.16 | Q6.14 | 32.6 mV | 4 | Coefficient rounding dominates |
| Q8.16 | Q6.15 | 5.5 mV | 1 | Smallest coefficient fraction under one PWM step |
| Q8.13 | Q6.15 | 5.6 mV | 1 | Both minimums together (21 × 21) |
| **Q8.16** | **Q6.18** | **0.44 mV** | **1** | **Used** |
| Q8.19 | Q6.21 | 0.14 mV | 1 | 27 × 27, the largest single-DSP multiply |
| Q8.16 | Q7.17 | 4.3 mV | 1 | Same 24 bits, twice the gain range |
| Q8.16 | Q5.19 | 21 V | 4,670 | $K_{p,o}$ clips at 16, and settling goes from 123.5 to 238.6 ms |
| Q6.16 | Q6.18 | 8.1 V | 49,306 | $\omega_{max}$ = 50 rev/s does not fit in ±32 |

- **Fraction bits.** 16 and 18 each sit 3 bits above the smallest width that keeps the error under one PWM step. Wider formats do not improve the closed loop: it stays within 1 count from Q8.13 / Q6.15 up. So 24 bits is a margin, not a minimum.
- **Integer bits.** 6 coefficient bits is the minimum for $K_{p,o}$ = 31.4. For signals, Q7.16 (±64) gives the same results as Q8.16 in all three scenarios. The design keeps Q8 because the no-load speed of 68.4 rev/s does not fit in ±64.
- **Q7.17 costs less than expected.** The alternatives above count halved coefficient resolution against it. For these gains the cost is 4.3 mV instead of 0.44 mV, still under half a PWM step, with the same closed-loop behaviour. It would lift the $K_{p,o}$ ceiling from 32 to 64. The RTL still uses Q6.18, but Q7.17 is the first thing to try if the outer loop needs to be faster.

The sweep covers the default gains, plus a derivative case ($K_d = 0.1\,K_p\tau_m$, $N = 10$) that gives the same thresholds. Much smaller gains would need more coefficient bits. The non-default widths were run only in the golden model, not in RTL simulation or Quartus, so this document makes no claim about their area or Fmax. The larger float-vs-fixed closed-loop $|\Delta u|$ (≤ 0.40 V) printed by `run_fixed()` comes from 1-count timing differences multiplied by $K_{p,i} \times 1.22$ rev/s per count, not from datapath precision.

### ADR-2: One time-shared multiplier per `pid_core`

**Context.** An update needs six products: $c_{pr}r$, $c_{py}y$, $c_{ad}D$, $c_{bd}\Delta y$, $c_{bi}\varepsilon$ and $c_{kt}(u-v)$. The inner loop has a budget of 5,000 clocks per sample.

**Alternatives.**
- Six parallel multipliers: one-cycle math, but six DSP blocks per core.
- One multiplier shared by both cores. The outer (+1…+12) and inner (+20…+31) windows do not overlap, so this would fit in time, but it couples the two cores.

**Decision and trade-off.** Each `pid_core` has one registered multiplier (`prod <= mul_a * mul_b`, 2-stage: registered operands and registered product) and a 13-state sequencer (`st` 1–12). Measured schedule: `u_valid` 11 clocks after `start`, new start accepted after 13 clocks. That uses 13 / 5,000 = 0.26 % of the inner period *(derived)*. Quartus reports **2 DSP blocks** for the whole design, one per core. The 11-clock latency is 0.22 µs, negligible next to the 25 µs duty reload delay. I approved one multiplier per core instead of one for both, so that `pid_core` stays a self-contained reusable module with its own bit-exact twin (`PidFixed`). The extra cost is one DSP block.

The schedule also orders the dependencies. $c_{kt}(u - v)$ needs $u$, so it is issued at `st10`, after `u` is registered, and $I$ is written back at `st12`. `u_valid` leaves at `st11`, before back-calculation finishes, so anti-windup adds no output latency.

### ADR-3: `vel_est`: shift-add constant multiply and a 3-stage pipeline

**Context.** Velocity comes from count differences: $\omega_{raw} = \Delta c \cdot K_{CNT}$ with `K_CNT = 80000` (exact, see 1.3), followed by a shift-only IIR:

$$
\mathrm{acc}[k] = \mathrm{acc}[k-1] + \omega_{raw}[k] - (\mathrm{acc}[k-1] \gg \texttt{SHIFT}),\qquad \omega[k] = \mathrm{sat}(\mathrm{acc}[k] \gg \texttt{SHIFT})
$$

With `SHIFT = 2` ($a = 1/4$), `acc` keeps 2 extra fraction bits (`ACC_W = W + SHIFT + 1 = 27`), so the DC gain is exactly 1. The −3 dB point is about 461 Hz *(derived)*, roughly 11 times above the inner crossover.

**Alternatives.**
- A DSP multiply for $\Delta c \cdot K_{CNT}$.
- The original single-cycle `vel_est` (commit `33bd1dc`).
- The 3-stage version (commit `f0ba196`).

**Decision and trade-off.** The multiply is a constant, so `const_mult.v` builds it from shifts and adds and uses no DSP. In the first Quartus compile, `cnt_prev → omega` failed 50 MHz: Fmax was 48.71 MHz (slack −0.530 ns) at slow 100 °C and 47.02 MHz (−1.266 ns) at slow −40 °C, because the subtract, the shift-add chain, the IIR and two saturations were all in one clock. `vel_est` now registers after the subtract (`dc_q`) and after the multiply (`w_q`). The results are bit-identical (same `velvec.hex` and closed-loop CSVs), latency grows by 2 clocks (inner start moves to +20), and the design now closes at **58.74 MHz / 56.44 MHz** (slack +2.977 / +2.281 ns). ALMs dropped from 2,252 to 2,198 and registers rose from 2,278 to 2,315. The slowest path is now inner `pid_core` `u` → `pwm_gen` `duty_pend`.

### ADR-4: Saturation, rounding and anti-windup policy

**Context.** Fixed-point overflow wraps in two's complement, and a saturated actuator winds up any integrator.

**Alternatives.**
- Truncation instead of rounding.
- Asymmetric saturation to $[-2^{W-1}, 2^{W-1}-1]$.
- Anti-windup: back-calculation, conditional integration (clamp), or none. All three are in the RTL and selectable per loop through `CTRL[2]` / `CTRL[3]`.

**Decision and trade-off.**
- **Convergent rounding everywhere bits are dropped** (`fxp_round_sat.v`: $y = (x + 2^{F-1} - 1 + x[F]) \gg F$). Round-half-to-even has no DC bias, which matters for the recursive D state and the PWM duty. It costs one adder and one bit select.
- **Symmetric saturation to $\pm(2^{W-1}-1)$.** The most negative code is never produced, so $-u_{max}$, `-duty_act` in `pwm_gen` and $-e$ can never wrap. The cost is one code of range.
- **Default is back-calculation (`aw_mode = 0`) plus a hard clamp of $I$ to $\pm u_{max}$.** Back-calculation keeps the integrator consistent with the clamped output, and the clamp bounds $I$ even if `c_kt = 0`. Clamping mode (`aw_mode = 1`) is kept as a runtime option and is verified by `pidvec_inner_clamp`.

### ADR-5: Single carrier timebase and a bit-exact testbench plant

**Context.** Three rates (20 kHz, 10 kHz, 1 kHz) have to stay phase-locked. Duty must change without cutting a PWM pulse. Gains must change atomically. And without a board, the closed loop can only be verified in simulation.

**Alternatives.**
- Independent counters per loop.
- Duty reload on `u_valid`.
- Direct-write gain registers.
- A float or `real`-valued plant in the testbench.

**Decision and trade-off.**
- `rate_gen.v` derives every strobe from one up/down carrier, so the loops cannot drift relative to the PWM. `stb_outer` fires on the same peak as an inner sample, and `stb_inner` is delayed by `PHASE = 16` clocks. The outer `u_valid` lands at +12, so the inner loop always uses the $\omega_{ref}$ computed in the same period.
- `pwm_gen.v` captures `duty_pend` on `u_valid` but loads `duty_act` only on `stb_valley`, where the center-aligned output is always off. This adds a fixed 25 µs delay (included as `Timing.t_load` in `loop_margins()`) in exchange for never truncating a pulse. `DEADTIME = 10` clocks (200 ns) separates `pwm_hi` and `pwm_lo`.
- `pid_regs.v` double-buffers every coefficient and limit, and CTRL.commit applies the whole shadow set on the next `stb_outer`. No update ever runs with a half-written gain set. Scenario 4 of `tb_cascaded_motor` checks this.
- `tb/dc_motor_plant.v` is an integer Q16.40 ZOH model (`PW = 56`, `F = 40`) with 128-bit intermediates. Its twin is `PlantFixed`, so the closed loop can be checked **bit for bit** instead of within a tolerance. 40 fraction bits are needed because the smallest entries are tiny: $A_d[2][0] = 2.26\times10^{-8}$ becomes 24,808 LSB, and $B_v[2] = 9.98\times10^{-8} \times 12/1250$ per duty count becomes about 1,054 LSB *(derived)*. `check_golden.check_plant()` shows the fixed plant tracking the float ZOH plant to $|\Delta\theta| = 7.3\times10^{-7}$ rev after 0.2 s. The plant is stiff (eigenvalue ratio about 24,600). An explicit Euler integrator would need $h < 2/1.4545\times10^{6} = 1.375$ µs *(derived)* to stay stable, about 18 times shorter than 25 µs. Exact ZOH has no such limit, which is what allows the 25 µs step.

---

## 4. Edge cases and verification

### 4.1 Failure modes and how the design handles them

| Failure mode | Where handled | How |
| --- | --- | --- |
| Two's-complement wrap on $e$, $\Delta y$, $\varepsilon$ | `pid_core.v` `u_e`, `u_dy`, `u_eps` | Computed in `W+1` bits, symmetrically saturated to `W` |
| Accumulator overflow | `pid_core.v` `v_sum`, `u_vsat`, `ovf` | `ACC_W+2`-bit sum, saturate, sticky flag in STATUS[2:3] |
| Negating the most negative code | `fxp_round_sat.v` | Symmetric limits $\pm(2^{W-1}-1)$ |
| Integrator windup | `pid_core.v` `i_bc` / `hold`, `i_clamp` | Back-calculation or conditional integration, plus a $\pm u_{max}$ clamp |
| Back-calculation offset with $K_i = 0$ | `pid_coeffs()` | `c_kt = 0` whenever `Ki = 0` |
| Integrator dead zone from rounding | `I_st` is Q8.34 | Never rounded (ADR-1) |
| DC bias from truncation | `fxp_round_sat.v` | Convergent rounding |
| Encoder counter wrap | `quad_decoder.v`, `vel_est.v` | Free-running 32-bit count; the difference is taken mod $2^{32}$ and then saturated to `DC_W = 16` bits |
| Position overflow | `cascaded_motor_top.v` `u_theta` | Count saturated to Q8.16 (±128 rev) before use |
| Metastability on A/B | `quad_decoder.v`, `cascaded_motor.sdc` | 2-FF synchronizers; `set_false_path -from [get_ports {enc_a enc_b}]` |
| Illegal quadrature transition | `quad_decoder.v` | Count held, sticky `err` → STATUS[4] |
| Cut PWM pulse on reload | `pwm_gen.v` | Reload only on `stb_valley` |
| Shoot-through | `pwm_gen.v` | `DEADTIME = 10` clocks on every edge |
| Half-applied gain set | `pid_regs.v` | Shadow registers + commit on `stb_outer` |
| Timing failure at 50 MHz | `vel_est.v` | 3-stage pipeline (ADR-3) |

Quantization limit cycles were not analysed separately. What the closed-loop benches show is a steady-state error within ±2 counts (step: −1 count; disturbance and saturation: 0 counts), with the step bench checking $|e| \le 2$ counts at the end of the run.

### 4.2 Verification artefacts

| Artefact | What it validates |
| --- | --- |
| `sim/fxp.py` `_selftest()` | Convergent rounding against exact rational rounding (exhaustive, small widths) and saturation limits |
| `sim/check_golden.py` | Vector replay, fixed vs float plant, fixed vs float PID, `pid_defaults.vh` vs `gains_*.hex` |
| `tb/tb_fxp_round_sat.v` | Exhaustive 10-bit rounding/saturation; 20,000 random 52 → 24-bit cases |
| `tb/tb_pid_core.v` | 12,000 updates over six vector sets (`inner_be_bc`, `outer_be`, `inner_kd_bc`, `inner_kd_tustin`, `inner_clamp`, `random_extreme`), bit-exact, latency checked on every update |
| `tb/tb_vel_est.v`, `tb/tb_pwm_gen.v` | 3,000 bit-exact samples each (`velvec.hex`, `pwmvec.hex`), including count jumps of ±60,000 that drive saturation |
| `tb/tb_rate_gen.v`, `tb/tb_quad_decoder.v`, `tb/tb_pid_regs.v` | Strobe periods and `PHASE`; direction, illegal transitions, wrap; shadow/commit and W1C |
| `tb/tb_cascaded_motor.v` | Closed loop with `dc_motor_plant` + `encoder_model`: scenarios 0–3 bit-exact against `closed_*.hex` (0 differing rows out of 3,000 / 3,000 / 8,000 / 8,000), plus clamp, X, idle, overshoot and commit-timing checks |
| `sim/compare_csv.py` | RTL vs golden overlay: `docs/img/rtl_vs_golden_{step,disturbance,saturation,saturation_off}.png` |
| `docs/img/phase1_margins.png` | Inner and outer open-loop Bode plots including ZOH, averaging, IIR and PWM delay |
| `sim/sweeps.py`, `results/sweep_*.csv`, `docs/img/sweep_*.png` | Word-length and $T_t$ sweeps on the bit-exact model; checks first that its default point equals `golden_fixed_saturation.csv` |
| `docs/img/phase2_*.png` | Float vs bit-exact fixed-point closed loop |
| `sim/questa/run_unit.do`, `run_closed_loop.do` | Reference simulator: all 7 unit benches and all 5 closed-loop scenarios pass in Questa at `f0ba196` |
| `quartus/cascaded_motor.qsf`, `.sdc` | Cyclone V `5CSEBA6U23I7`: 2,198 ALMs, 2,315 registers, 2 DSP, 0 block RAM bits; Fmax 58.74 / 56.44 MHz against a 20 ns constraint |

To regenerate everything that depends on the tuning: `python sim/dc_motor_cascaded_pid.py --phase all`, then `python sim/check_golden.py`. The run is deterministic: the vector generators use fixed seeds (`seed=1`, `seed=2`).
