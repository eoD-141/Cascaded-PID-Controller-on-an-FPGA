#!/usr/bin/env python3
"""Golden reference model for the cascaded PID motor controller.

Phase 1 (this file, --phase float): floating-point reference.
  * continuous DC motor model and its derived constants
  * exact ZOH discretization (scipy.signal.cont2discrete)
  * gain design for the inner velocity loop and the outer position loop
  * loop margins from the frequency response, including sampling delays
  * closed-loop simulation of the three testbench scenarios
  * plots (docs/img/) and reference CSVs (results/)

Later phases add the bit-exact fixed-point model and the .hex export.

Units used everywhere in the controller (and later in the RTL):
  position  theta : rev
  velocity  omega : rev/s
  voltage   u     : V
The plant keeps current in A and load torque in N*m.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
from dataclasses import dataclass, field

import numpy as np
from scipy.signal import cont2discrete

TWO_PI = 2.0 * math.pi
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


# --------------------------------------------------------------------------
# Parameters
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class Motor:
    """U. Michigan CTMS 'DC Motor Position' example parameters (SI units)."""
    J: float = 3.2284e-6     # kg*m^2
    b: float = 3.5077e-6     # N*m*s
    Kt: float = 0.0274       # N*m/A
    Ke: float = 0.0274       # V/(rad/s)
    R: float = 4.0           # ohm
    L: float = 2.75e-6       # H


@dataclass(frozen=True)
class Timing:
    f_clk: float = 50e6       # system clock, Hz
    f_pwm: float = 20e3       # PWM carrier, Hz (center-aligned)
    f_inner: float = 10e3     # inner (velocity) loop, Hz
    f_outer: float = 1e3      # outer (position) loop, Hz
    cpr: int = 8192           # encoder counts/rev (2048 lines x4)
    vel_iir_shift: int = 2    # vel_est IIR: y += (x - y) * 2^-k

    @property
    def h_in(self) -> float:
        return 1.0 / self.f_inner

    @property
    def h_out(self) -> float:
        return 1.0 / self.f_outer

    @property
    def t_load(self) -> float:
        """Sample-to-actuation delay: strobe at carrier peak, duty loads at
        the next carrier valley = half a carrier period."""
        return 0.5 / self.f_pwm

    @property
    def pwm_steps(self) -> int:
        """Duty resolution of the up/down counter (clocks per half period)."""
        return int(round(self.f_clk / (2.0 * self.f_pwm)))


@dataclass
class PidGains:
    """Continuous-time parallel-form gains plus implementation options."""
    Kp: float
    Ki: float = 0.0
    Kd: float = 0.0
    N: float = 10.0          # derivative filter: Tf = Kd / (Kp * N)
    b: float = 1.0           # setpoint weight on P
    Tt: float | None = None  # back-calculation time constant (None -> auto)
    u_max: float = 1.0       # symmetric output clamp
    integ: str = "be"        # 'be' (Backward Euler) or 'tustin'
    aw_mode: str = "backcalc"  # 'backcalc', 'clamp' or 'off'


@dataclass
class Design:
    motor: Motor = field(default_factory=Motor)
    timing: Timing = field(default_factory=Timing)
    v_max: float = 12.0        # V, inner output clamp and bus voltage
    omega_max: float = 50.0    # rev/s, outer output clamp
    inner: PidGains | None = None
    outer: PidGains | None = None


# --------------------------------------------------------------------------
# Plant
# --------------------------------------------------------------------------
def plant_ss(m: Motor):
    """State x = [i (A), omega (rev/s), theta (rev)], input w = [V, T_load]."""
    A = np.array([
        [-m.R / m.L, -m.Ke * TWO_PI / m.L, 0.0],
        [m.Kt / (m.J * TWO_PI), -m.b / m.J, 0.0],
        [0.0, 1.0, 0.0],
    ])
    B = np.array([
        [1.0 / m.L, 0.0],
        [0.0, -1.0 / (m.J * TWO_PI)],
        [0.0, 0.0],
    ])
    C = np.eye(3)
    D = np.zeros((3, 2))
    return A, B, C, D


def plant_zoh(m: Motor, h: float):
    A, B, C, D = plant_ss(m)
    Ad, Bd, *_ = cont2discrete((A, B, C, D), h, method="zoh")
    return Ad, Bd


def plant_constants(m: Motor, v: float) -> dict:
    den = m.Kt * m.Ke + m.R * m.b
    w_nl = v * m.Kt / den                       # rad/s
    return {
        "no_load_speed_rad_s": w_nl,
        "no_load_speed_rev_s": w_nl / TWO_PI,
        "tau_m_s": m.J * m.R / den,
        "tau_e_s": m.L / m.R,
        "stall_current_A": v / m.R,
        "stall_torque_Nm": m.Kt * v / m.R,
        # first-order velocity gain V -> rev/s (electrical pole neglected)
        "K_omega_rev_s_per_V": m.Kt / den / TWO_PI,
    }


# --------------------------------------------------------------------------
# Discrete PID (the exact equations the RTL implements, in float)
# --------------------------------------------------------------------------
def pid_coeffs(g: PidGains, h: float) -> dict:
    """Map continuous gains to the six RTL coefficients.

    P[k]  = c_pr*r - c_py*y
    D[k]  = c_ad*D[k-1] - c_bd*(y[k]-y[k-1])     (backward difference)
    I-[k] = I[k-1] + c_bi*eps[k]                 (eps = e or e+e_prev)
    v     = P + I- + D ;  u = clamp(v)
    I[k]  = I-[k] + c_kt*(u - v)                 (back-calculation)
    """
    if g.Kd > 0.0:
        Tf = g.Kd / (g.Kp * g.N)
        c_ad = Tf / (Tf + h)
        c_bd = g.Kd / (Tf + h)
    else:
        c_ad = 0.0
        c_bd = 0.0
    c_bi = g.Ki * h * (0.5 if g.integ == "tustin" else 1.0)
    if g.Tt is None:
        # Fallback when no Tt is given: sqrt(Ti*Td), or Ti without D.
        Ti = g.Kp / g.Ki if g.Ki > 0 else 1.0
        Td = g.Kd / g.Kp if g.Kp > 0 else 0.0
        Tt = math.sqrt(Ti * Td) if Td > 0 else Ti
    else:
        Tt = g.Tt
    # Back-calculation only makes sense when there is an integrator: with
    # Ki = 0 it would build up a pure offset in I that nothing removes.
    c_kt = h / Tt if (g.aw_mode == "backcalc" and g.Ki > 0) else 0.0
    return {"c_pr": g.Kp * g.b, "c_py": g.Kp, "c_bi": c_bi,
            "c_ad": c_ad, "c_bd": c_bd, "c_kt": c_kt, "Tt": Tt}


class PidFloat:
    def __init__(self, g: PidGains, h: float):
        self.g = g
        self.c = pid_coeffs(g, h)
        self.reset()

    def reset(self):
        self.I = 0.0
        self.D = 0.0
        self.y_prev = None
        self.e_prev = 0.0
        self.sat = False

    def step(self, r: float, y: float) -> float:
        c, g = self.c, self.g
        if self.y_prev is None:
            self.y_prev = y
        e = r - y
        dy = y - self.y_prev
        eps = e + self.e_prev if g.integ == "tustin" else e
        P = c["c_pr"] * r - c["c_py"] * y
        self.D = c["c_ad"] * self.D - c["c_bd"] * dy
        I_minus = self.I + c["c_bi"] * eps
        v = P + I_minus + self.D
        u = min(max(v, -g.u_max), g.u_max)
        self.sat = u != v
        if g.aw_mode == "backcalc":
            I_new = I_minus + c["c_kt"] * (u - v)
        elif g.aw_mode == "clamp":
            # conditional integration: hold I when saturated and the error
            # would drive further into saturation
            I_new = self.I if (self.sat and e * v > 0) else I_minus
        else:
            I_new = I_minus
        self.I = min(max(I_new, -g.u_max), g.u_max)
        self.y_prev = y
        self.e_prev = e
        return u


# --------------------------------------------------------------------------
# Gain design
# --------------------------------------------------------------------------
def design_gains(d: Design, fc_inner: float = 40.0, ratio: float = 8.0,
                 kd_inner_frac: float = 0.0, kd_outer_frac: float = 0.0,
                 ti_frac: float = 0.5, tt_inner: float = 2e-3) -> Design:
    """Inner: PI whose zero cancels the mechanical pole, crossover fc_inner.
    Outer: P(D) on the integrator, crossover fc_inner / ratio.

    The inner crossover is limited by encoder quantization rather than by
    the sample rate: one count per inner sample is f_inner/cpr rev/s, and
    Kp_i turns that into a voltage step on every sample.
    """
    pc = plant_constants(d.motor, d.v_max)
    K, tau = pc["K_omega_rev_s_per_V"], pc["tau_m_s"]
    wc_i = TWO_PI * fc_inner
    Kp_i = wc_i * tau / K
    Ki_i = Kp_i / (ti_frac * tau)   # ti_frac = 1 cancels the motor pole
    Kd_i = kd_inner_frac * Kp_i * tau
    d.inner = PidGains(Kp=Kp_i, Ki=Ki_i, Kd=Kd_i, N=10.0, b=1.0,
                       Tt=tt_inner, u_max=d.v_max)
    wc_o = wc_i / ratio
    Kp_o = wc_o
    Kd_o = kd_outer_frac * Kp_o / wc_i
    d.outer = PidGains(Kp=Kp_o, Ki=0.0, Kd=Kd_o, N=10.0, b=1.0,
                       u_max=d.omega_max)
    return d


# --------------------------------------------------------------------------
# Frequency-domain margins (delays modelled as pure delays)
# --------------------------------------------------------------------------
def _pid_freq(g: PidGains, h: float, w: np.ndarray) -> np.ndarray:
    """Error-path response of the discrete PID (b and D-on-y ignored for the
    loop gain: D acts on y, which is the feedback path, so it is included;
    the setpoint weight only affects the reference path)."""
    c = pid_coeffs(g, h)
    z = np.exp(1j * w * h)
    if g.integ == "tustin":
        Ci = c["c_bi"] * (1 + 1 / z) / (1 - 1 / z)
    else:
        Ci = c["c_bi"] / (1 - 1 / z)
    Cd = c["c_bd"] * (1 - 1 / z) / (1 - c["c_ad"] / z)
    return c["c_py"] + Ci + Cd


def _margins(w: np.ndarray, L: np.ndarray) -> dict:
    mag = np.abs(L)
    ph = np.unwrap(np.angle(L))
    out = {"wc": float("nan"), "pm_deg": float("nan"),
           "gm_db": float("inf"), "w180": float("nan")}
    idx = np.where((mag[:-1] >= 1) & (mag[1:] < 1))[0]
    if idx.size:
        i = idx[0]
        out["wc"] = float(w[i])
        out["pm_deg"] = float(180 + np.degrees(ph[i]))
    idx = np.where((ph[:-1] > -np.pi) & (ph[1:] <= -np.pi))[0]
    if idx.size:
        i = idx[0]
        out["w180"] = float(w[i])
        out["gm_db"] = float(-20 * np.log10(mag[i]))
    return out


def loop_margins(d: Design) -> dict:
    t, m = d.timing, d.motor
    A, B, *_ = plant_ss(m)
    w = np.logspace(0, math.log10(math.pi / t.h_in * 0.999), 4000)
    # plant V -> omega
    G = np.array([np.linalg.solve(1j * wi * np.eye(3) - A, B[:, 0])[1]
                  for wi in w])
    h = t.h_in
    zoh = np.exp(-1j * w * h / 2) * np.sinc(w * h / (2 * np.pi))
    # velocity from count differences = average over one sample
    meas = np.exp(-1j * w * h / 2) * np.sinc(w * h / (2 * np.pi))
    k = t.vel_iir_shift
    a = 2.0 ** -k
    z = np.exp(1j * w * h)
    iir = a / (1 - (1 - a) / z)
    delay = np.exp(-1j * w * t.t_load)
    Ci = _pid_freq(d.inner, h, w)
    L_in = Ci * G * zoh * meas * iir * delay
    res = {"inner": _margins(w, L_in)}
    # outer: closed inner loop * integrator, sampled at h_out
    T_in = L_in / (1 + L_in) / (meas * iir)   # omega/omega_ref (true speed)
    w_o = w[w < math.pi / t.h_out * 0.999]
    T_o = T_in[: w_o.size]
    ho = t.h_out
    zoh_o = np.exp(-1j * w_o * ho / 2) * np.sinc(w_o * ho / (2 * np.pi))
    Co = _pid_freq(d.outer, ho, w_o)
    L_out = Co * T_o / (1j * w_o) * zoh_o
    res["outer"] = _margins(w_o, L_out)
    res["_curves"] = (w, L_in, w_o, L_out)
    return res


# --------------------------------------------------------------------------
# Closed-loop time simulation (float controller, physical quantization)
# --------------------------------------------------------------------------
@dataclass
class Scenario:
    name: str
    t_end: float
    theta_ref: list   # [(t, value)] piecewise constant
    t_load: list      # [(t, value N*m)] piecewise constant


def _pw(sched, t):
    v = 0.0
    for ts, val in sched:
        if t >= ts - 1e-12:
            v = val
    return v


def simulate(d: Design, sc: Scenario, aw_mode: str | None = None) -> dict:
    """Event-exact hybrid simulation.

    All plant inputs are piecewise constant on a 25 us grid (half a PWM
    carrier), so stepping the ZOH-discretized plant on that grid is exact.
    Per inner sample k (time k*h_in, at a carrier peak):
      1. sample encoder count = floor(theta * cpr)
      2. vel_est: delta count -> rev/s, then shift IIR
      3. every 10th sample: outer PID first -> omega_ref (clamped)
      4. inner PID -> u (clamped); PWM duty quantized to pwm_steps
      5. duty takes effect half a carrier later (next valley)
    """
    t = d.timing
    inner = PidGains(**{**d.inner.__dict__})
    outer = PidGains(**{**d.outer.__dict__})
    if aw_mode is not None:
        inner.aw_mode = aw_mode
        outer.aw_mode = aw_mode
    pin = PidFloat(inner, t.h_in)
    pout = PidFloat(outer, t.h_out)

    h_p = t.t_load                     # 25 us plant grid
    sub = int(round(t.h_in / h_p))     # 4 plant steps per inner sample
    load_step = int(round(t.t_load / h_p))
    ratio = int(round(t.h_out / t.h_in))
    Ad, Bd = plant_zoh(d.motor, h_p)
    a = [[float(Ad[i][j]) for j in range(3)] for i in range(3)]
    bv = [float(Bd[i][0]) for i in range(3)]
    bt = [float(Bd[i][1]) for i in range(3)]

    n_in = int(round(sc.t_end / t.h_in))
    x0 = x1 = x2 = 0.0
    v_applied = 0.0
    v_pending = 0.0
    cnt_prev = 0
    w_est = 0.0
    alpha = 2.0 ** -t.vel_iir_shift
    omega_ref = 0.0
    q = t.pwm_steps
    log = {k: np.zeros(n_in) for k in
           ("t", "theta_ref", "theta_meas", "omega_ref", "omega_meas",
            "u_pwm", "theta_true", "omega_true", "i", "I_in", "sat_in")}
    for k in range(n_in):
        tk = k * t.h_in
        th_ref = _pw(sc.theta_ref, tk)
        cnt = math.floor(x2 * t.cpr)
        th_meas = cnt / t.cpr
        w_raw = (cnt - cnt_prev) * t.f_inner / t.cpr
        cnt_prev = cnt
        w_est += (w_raw - w_est) * alpha
        if k % ratio == 0:
            omega_ref = pout.step(th_ref, th_meas)
        u = pin.step(omega_ref, w_est)
        duty = round(u / d.v_max * q)
        v_pending = duty / q * d.v_max
        log["t"][k] = tk
        log["theta_ref"][k] = th_ref
        log["theta_meas"][k] = th_meas
        log["omega_ref"][k] = omega_ref
        log["omega_meas"][k] = w_est
        log["u_pwm"][k] = v_pending
        log["theta_true"][k] = x2
        log["omega_true"][k] = x1
        log["i"][k] = x0
        log["I_in"][k] = pin.I
        log["sat_in"][k] = 1.0 if pin.sat else 0.0
        for s in range(sub):
            if s == load_step:
                v_applied = v_pending
            tl = _pw(sc.t_load, tk + s * h_p)
            n0 = a[0][0] * x0 + a[0][1] * x1 + a[0][2] * x2 + bv[0] * v_applied + bt[0] * tl
            n1 = a[1][0] * x0 + a[1][1] * x1 + a[1][2] * x2 + bv[1] * v_applied + bt[1] * tl
            n2 = a[2][0] * x0 + a[2][1] * x1 + a[2][2] * x2 + bv[2] * v_applied + bt[2] * tl
            x0, x1, x2 = n0, n1, n2
    return log


def step_metrics(log: dict, t0: float, target: float, start: float,
                 band: float = 0.02, cpr: int = 8192) -> dict:
    t = log["t"]
    y = log["theta_meas"]
    sel = t >= t0
    tt, yy = t[sel], y[sel]
    span = target - start
    peak = np.max((yy - start) * np.sign(span))
    overshoot = max(0.0, (peak - abs(span)) / abs(span) * 100)
    err = np.abs(yy - target)
    tol = band * abs(span)
    outside = np.where(err > tol)[0]
    ts = float(tt[outside[-1] + 1] - t0) if outside.size and outside[-1] + 1 < tt.size else (0.0 if not outside.size else float("nan"))
    tail = err[tt >= tt[-1] - 0.02]
    return {"overshoot_pct": overshoot, "settling_s": ts,
            "sse_counts": float(np.max(tail) * cpr)}


def disturbance_metrics(log: dict, t0: float, cpr: int = 8192) -> dict:
    t = log["t"]
    sel = t >= t0
    e = (log["theta_meas"][sel] - log["theta_ref"][sel]) * cpr
    peak_i = int(np.argmax(np.abs(e)))
    within = np.where(np.abs(e) > 1)[0]
    rec = float(t[sel][within[-1]] - t0) if within.size else 0.0
    tail = np.abs(e[t[sel] >= t[-1] - 0.02])
    return {"peak_dev_counts": float(abs(e[peak_i])),
            "peak_dev_deg": float(abs(e[peak_i]) / cpr * 360),
            "recovery_to_1count_s": rec,
            "final_err_counts": float(np.max(tail))}


# --------------------------------------------------------------------------
# Output helpers
# --------------------------------------------------------------------------
def write_csv(path: str, log: dict):
    keys = ["t", "theta_ref", "theta_meas", "omega_ref", "omega_meas", "u_pwm"]
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(keys)
        for row in zip(*(log[k] for k in keys)):
            w.writerow([f"{v:.9g}" for v in row])


def plot_scenario(path: str, title: str, logs: dict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(9, 8), sharex=True)
    for label, log in logs.items():
        t = log["t"] * 1e3
        ax[0].plot(t, log["theta_meas"], label=f"theta_meas {label}")
        ax[1].plot(t, log["omega_meas"], label=f"omega_meas {label}")
        ax[1].plot(t, log["omega_ref"], "--", label=f"omega_ref {label}")
        ax[2].plot(t, log["u_pwm"], label=f"u {label}")
    first = next(iter(logs.values()))
    ax[0].plot(first["t"] * 1e3, first["theta_ref"], "k:", label="theta_ref")
    ax[0].set_ylabel("position (rev)")
    ax[1].set_ylabel("velocity (rev/s)")
    ax[2].set_ylabel("voltage (V)")
    ax[2].set_xlabel("time (ms)")
    for a in ax:
        a.grid(True, alpha=0.3)
        a.legend(fontsize=8, loc="best")
    ax[0].set_title(title)
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def plot_margins(path: str, curves):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    w, L_in, w_o, L_out = curves
    fig, ax = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
    for ww, L, lbl in ((w, L_in, "inner loop"), (w_o, L_out, "outer loop")):
        f = ww / TWO_PI
        ax[0].semilogx(f, 20 * np.log10(np.abs(L)), label=lbl)
        ax[1].semilogx(f, np.degrees(np.unwrap(np.angle(L))), label=lbl)
    ax[0].axhline(0, color="k", lw=0.8)
    ax[1].axhline(-180, color="k", lw=0.8)
    ax[0].set_ylabel("|L| (dB)")
    ax[1].set_ylabel("phase (deg)")
    ax[1].set_xlabel("frequency (Hz)")
    for a in ax:
        a.grid(True, which="both", alpha=0.3)
        a.legend()
    ax[0].set_title("Open-loop gain with ZOH, measurement and PWM delays")
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


# --------------------------------------------------------------------------
# Scenarios (match tb_cascaded_motor.v)
# --------------------------------------------------------------------------
def scenarios(d: Design) -> dict:
    t_stall = plant_constants(d.motor, d.v_max)["stall_torque_Nm"]
    return {
        "step": Scenario("step", 0.30, [(0.0, 0.0), (0.010, 1.0)], []),
        "disturbance": Scenario("disturbance", 0.30, [(0.0, 0.0)],
                                [(0.020, 0.25 * t_stall)]),
        "saturation": Scenario("saturation", 0.80,
                               [(0.0, 0.0), (0.010, 20.0)], []),
    }


def run_float(d: Design, outdir_img: str, outdir_res: str) -> dict:
    os.makedirs(outdir_img, exist_ok=True)
    os.makedirs(outdir_res, exist_ok=True)
    pc = plant_constants(d.motor, d.v_max)
    print("== Plant (CTMS DC Motor Position parameters, V = %.1f V)" % d.v_max)
    for k, v in pc.items():
        print(f"   {k:24s} {v:.6g}")

    print("== Gains")
    for name, g, h in (("inner", d.inner, d.timing.h_in),
                       ("outer", d.outer, d.timing.h_out)):
        c = pid_coeffs(g, h)
        print(f"   {name}: Kp={g.Kp:.6g} Ki={g.Ki:.6g} Kd={g.Kd:.6g} N={g.N} "
              f"b={g.b} u_max={g.u_max} Tt={c['Tt']:.6g}")
        print("          " + " ".join(f"{k}={v:.6g}" for k, v in c.items()
                                      if k.startswith("c_")))
    noise_v = d.inner.Kp * d.timing.f_inner / d.timing.cpr
    print(f"   one encoder count/sample = {d.timing.f_inner / d.timing.cpr:.4f}"
          f" rev/s -> {noise_v:.3f} V of inner P action (before IIR)")

    mg = loop_margins(d)
    print("== Margins (frequency response incl. ZOH, averaging, IIR, PWM delay)")
    for k in ("inner", "outer"):
        m = mg[k]
        print(f"   {k}: crossover {m['wc'] / TWO_PI:.2f} Hz, PM {m['pm_deg']:.1f} deg,"
              f" GM {m['gm_db']:.1f} dB at {m['w180'] / TWO_PI:.1f} Hz")
    plot_margins(os.path.join(outdir_img, "phase1_margins.png"), mg["_curves"])

    results = {"plant": pc, "margins": {k: mg[k] for k in ("inner", "outer")}}
    sc = scenarios(d)
    print("== Closed-loop scenarios")
    log = simulate(d, sc["step"])
    m = step_metrics(log, 0.010, 1.0, 0.0)
    results["step"] = m
    print("   step 0->1 rev:", {k: round(v, 4) for k, v in m.items()})
    write_csv(os.path.join(outdir_res, "golden_float_step.csv"), log)
    plot_scenario(os.path.join(outdir_img, "phase1_step.png"),
                  "Step 0 -> 1 rev (float model)", {"": log})

    log = simulate(d, sc["disturbance"])
    m = disturbance_metrics(log, 0.020)
    results["disturbance"] = m
    print("   load step 25% stall:", {k: round(v, 4) for k, v in m.items()})
    write_csv(os.path.join(outdir_res, "golden_float_disturbance.csv"), log)
    plot_scenario(os.path.join(outdir_img, "phase1_disturbance.png"),
                  "Load torque step, 25% of stall (float model)", {"": log})

    logs = {}
    for mode in ("backcalc", "clamp", "off"):
        lg = simulate(d, sc["saturation"], aw_mode=mode)
        m = step_metrics(lg, 0.010, 20.0, 0.0)
        m["inner_I_peak_V"] = float(np.max(np.abs(lg["I_in"])))
        m["inner_sat_ms"] = float(np.sum(lg["sat_in"]) * d.timing.h_in * 1e3)
        accel = (lg["t"] > 0.010) & (lg["t"] < 0.150)
        m["omega_peak_rev_s"] = float(np.max(lg["omega_true"][accel]))
        results[f"saturation_{mode}"] = m
        print(f"   step 0->20 rev, aw={mode}:",
              {k: round(v, 4) for k, v in m.items()})
        logs[f"aw={mode}"] = lg
    write_csv(os.path.join(outdir_res, "golden_float_saturation.csv"),
              logs["aw=backcalc"])
    plot_scenario(os.path.join(outdir_img, "phase1_saturation.png"),
                  "Step 0 -> 20 rev, saturation recovery (float model)", logs)
    return results



# --------------------------------------------------------------------------
# Phase 2: bit-exact fixed-point model, export and test vectors
# --------------------------------------------------------------------------
import sys as _sys
_sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fxp  # noqa: E402
from golden_fixed import (FMT, Fmt, COEF_NAMES, PidFixed, VelEstFixed,  # noqa: E402
                          PlantFixed, quantize_coeffs, theta_from_count,
                          pwm_k, duty_from_u)

K_PWM_FRAC = 8


@dataclass
class FixedConfig:
    """Everything the RTL and testbench need, as integers."""
    inner_c: dict
    outer_c: dict
    v_max: int            # Q8.16 V
    omega_max: int        # Q8.16 rev/s
    k_cnt: int            # Q.16 rev/s per count per sample
    k_pwm: int            # counts per V, Q.8
    half_period: int
    cpr_log2: int
    vel_shift: int
    warnings: list


def fixed_config(d: Design, fmt: Fmt = FMT) -> FixedConfig:
    """Quantize a design to `fmt`. The RTL uses the default FMT; other formats
    are only for the word-length sweep (sim/sweeps.py)."""
    t = d.timing
    ci, wi = quantize_coeffs(pid_coeffs(d.inner, t.h_in), fmt)
    co, wo = quantize_coeffs(pid_coeffs(d.outer, t.h_out), fmt)
    cpr_log2 = int(round(math.log2(t.cpr)))
    assert 1 << cpr_log2 == t.cpr, "cpr must be a power of two"
    k_cnt = fxp.to_q(t.f_inner / t.cpr, fmt.Q_FRAC)
    assert k_cnt / (1 << fmt.Q_FRAC) == t.f_inner / t.cpr, "K_CNT not exact"
    return FixedConfig(
        inner_c=ci, outer_c=co,
        v_max=fxp.sat(fxp.to_q(d.v_max, fmt.Q_FRAC), fmt.W),
        omega_max=fxp.sat(fxp.to_q(d.omega_max, fmt.Q_FRAC), fmt.W),
        k_cnt=k_cnt,
        k_pwm=pwm_k(d.v_max, t.pwm_steps, K_PWM_FRAC),
        half_period=t.pwm_steps, cpr_log2=cpr_log2,
        vel_shift=t.vel_iir_shift,
        warnings=[f"inner {w}" for w in wi] + [f"outer {w}" for w in wo])


def _aw_code(mode: str) -> int:
    return 1 if mode == "clamp" else 0


def simulate_fixed(d: Design, fc: FixedConfig, sc: Scenario,
                   aw_mode: str | None = None, fmt: Fmt = FMT) -> dict:
    """Bit-exact closed loop, same event order as simulate() and the RTL.

    The plant advances on the 25 us grid (carrier peaks and valleys). The
    duty computed at inner sample k (a carrier peak) takes effect at the
    next valley, 25 us later.
    """
    t = d.timing
    mode_i = aw_mode or d.inner.aw_mode
    mode_o = aw_mode or d.outer.aw_mode
    ci = dict(fc.inner_c)
    co = dict(fc.outer_c)
    if mode_i == "off":
        ci["c_kt"] = 0
    if mode_o == "off":
        co["c_kt"] = 0
    pin = PidFixed(ci, fc.v_max, _aw_code(mode_i), d.inner.integ == "tustin", fmt)
    pout = PidFixed(co, fc.omega_max, _aw_code(mode_o),
                    d.outer.integ == "tustin", fmt)
    vel = VelEstFixed(fc.k_cnt, fc.vel_shift, fmt)
    h_p = t.t_load
    Ad, Bd = plant_zoh(d.motor, h_p)
    plant = PlantFixed(Ad, Bd, d.v_max, fc.half_period, fmt)
    sub = int(round(t.h_in / h_p))
    ratio = int(round(t.h_out / t.h_in))
    n_in = int(round(sc.t_end / t.h_in))
    duty_applied = 0
    duty_pending = 0
    omega_ref = 0
    cols = ("t_us", "theta_ref", "theta_meas", "omega_ref", "omega_meas",
            "u_pwm", "duty", "count", "I_in", "sat_in", "omega_true")
    log = {k: [0] * n_in for k in cols}
    for k in range(n_in):
        tk = k * t.h_in
        th_ref = fxp.sat(fxp.to_q(_pw(sc.theta_ref, tk), fmt.Q_FRAC), fmt.W)
        cnt = plant.count(fc.cpr_log2)
        th_meas = theta_from_count(cnt, fc.cpr_log2, fmt)
        w_meas = vel.step(cnt)
        if k % ratio == 0:
            omega_ref = pout.step(th_ref, th_meas)
        u = pin.step(omega_ref, w_meas)
        duty_pending = duty_from_u(u, fc.k_pwm, fc.half_period, K_PWM_FRAC,
                                   fmt)
        for key, val in zip(cols, (int(round(tk * 1e6)), th_ref, th_meas,
                                   omega_ref, w_meas, u, duty_pending, cnt,
                                   pin.I, int(pin.sat), plant.x[1])):
            log[key][k] = val
        for s in range(sub):
            if s == 1:                 # carrier valley, 25 us after the peak
                duty_applied = duty_pending
            tl = plant.tload_q(_pw(sc.t_load, tk + s * h_p))
            plant.step(duty_applied, tl)
    return log


def fixed_to_float(log: dict, fmt: Fmt = FMT) -> dict:
    sc16 = float(1 << fmt.Q_FRAC)
    out = {"t": np.array(log["t_us"]) * 1e-6}
    for k in ("theta_ref", "theta_meas", "omega_ref", "omega_meas", "u_pwm"):
        out[k] = np.array(log[k]) / sc16
    return out


def write_fixed_csv(path: str, log: dict):
    keys = ["t_us", "theta_ref", "theta_meas", "omega_ref", "omega_meas",
            "u_pwm", "duty"]
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(keys)
        for row in zip(*(log[k] for k in keys)):
            w.writerow(row)


def plot_float_vs_fixed(path: str, title: str, lf: dict, lx: dict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(4, 1, figsize=(9, 10), sharex=True)
    t = lf["t"] * 1e3
    ax[0].plot(t, lf["theta_meas"], label="float")
    ax[0].plot(t, lx["theta_meas"], "--", label="fixed")
    ax[0].plot(t, lf["theta_ref"], "k:", label="theta_ref")
    ax[1].plot(t, lf["omega_meas"], label="float")
    ax[1].plot(t, lx["omega_meas"], "--", label="fixed")
    ax[2].plot(t, lf["u_pwm"], label="float")
    ax[2].plot(t, lx["u_pwm"], "--", label="fixed")
    ax[3].plot(t, (lx["theta_meas"] - lf["theta_meas"]) * 8192,
               label="theta fixed - float (counts)")
    ax[0].set_ylabel("position (rev)")
    ax[1].set_ylabel("velocity (rev/s)")
    ax[2].set_ylabel("voltage (V)")
    ax[3].set_ylabel("difference (counts)")
    ax[3].set_xlabel("time (ms)")
    for a in ax:
        a.grid(True, alpha=0.3)
        a.legend(fontsize=8)
    ax[0].set_title(title)
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def _write_hex(path: str, words: list, w: int):
    with open(path, "w") as f:
        for x in words:
            f.write(fxp.to_hex(x, w) + "\n")


def export_all(d: Design, fc: FixedConfig, hexdir: str, incdir: str) -> list:
    """Write every .hex file, pid_defaults.vh and a manifest."""
    os.makedirs(hexdir, exist_ok=True)
    os.makedirs(incdir, exist_ok=True)
    t = d.timing
    W, CW, PW = FMT.W, FMT.CW, FMT.PW
    man = []
    _write_hex(os.path.join(hexdir, "gains_inner.hex"),
               [fc.inner_c[k] for k in COEF_NAMES], CW)
    man.append(("gains_inner.hex", f"Q{FMT.C_INT}.{FMT.C_FRAC}", CW, 6,
                " ".join(COEF_NAMES)))
    _write_hex(os.path.join(hexdir, "gains_outer.hex"),
               [fc.outer_c[k] for k in COEF_NAMES], CW)
    man.append(("gains_outer.hex", f"Q{FMT.C_INT}.{FMT.C_FRAC}", CW, 6,
                " ".join(COEF_NAMES)))
    _write_hex(os.path.join(hexdir, "limits.hex"),
               [fc.omega_max, fc.v_max], W)
    man.append(("limits.hex", f"Q{FMT.Q_INT}.{FMT.Q_FRAC}", W, 2,
                "OMEGA_MAX V_MAX"))
    Ad, Bd = plant_zoh(d.motor, t.t_load)
    pl = PlantFixed(Ad, Bd, d.v_max, fc.half_period)
    _write_hex(os.path.join(hexdir, "plant_Ad.hex"),
               [pl.Ad[i][j] for i in range(3) for j in range(3)], PW)
    man.append(("plant_Ad.hex", f"Q{FMT.P_INT}.{FMT.P_FRAC}", PW, 9,
                "row-major Ad (25 us ZOH), states i omega theta"))
    _write_hex(os.path.join(hexdir, "plant_Bd.hex"),
               [pl.Bv[i] for i in range(3)] + [pl.Bt[i] for i in range(3)], PW)
    man.append(("plant_Bd.hex", f"Q{FMT.P_INT}.{FMT.P_FRAC}", PW, 6,
                "Bv[0..2] (per duty count) then Bt[0..2] (per N*m)"))
    with open(os.path.join(hexdir, "manifest.txt"), "w") as f:
        f.write("# file  format  width_bits  words  contents\n")
        for row in man:
            f.write("  ".join(str(x) for x in row) + "\n")
        f.write(f"# W={W} CW={CW} ACC_W={FMT.ACC_W} I_W={FMT.I_W} PW={PW}\n")
        f.write(f"# K_CNT={fc.k_cnt} K_PWM={fc.k_pwm} (Q.{K_PWM_FRAC}) "
                f"HALF_PERIOD={fc.half_period} CPR_LOG2={fc.cpr_log2} "
                f"VEL_SHIFT={fc.vel_shift}\n")
    # Verilog reset values
    def vh(name, val, w):
        sign = "-" if val < 0 else ""
        return f"localparam signed [{w - 1}:0] {name} = {sign}{w}'sd{abs(val)};"
    lines = [
        "// Generated by sim/dc_motor_cascaded_pid.py -- do not edit.",
        f"// Signals Q{FMT.Q_INT}.{FMT.Q_FRAC}, coefficients Q{FMT.C_INT}.{FMT.C_FRAC}.",
        "// Included inside module bodies: no include guard, because each",
        "// module that includes it needs its own copy of the localparams.",
    ]
    for loop, c in (("IN", fc.inner_c), ("OUT", fc.outer_c)):
        for k in COEF_NAMES:
            lines.append(vh(f"DEF_{loop}_{k.upper()}", c[k], CW))
    lines.append(vh("DEF_OMEGA_MAX", fc.omega_max, W))
    lines.append(vh("DEF_V_MAX", fc.v_max, W))
    lines.append("/* verilator lint_off UNUSEDPARAM */")
    lines.append(f"localparam integer DEF_K_CNT = {fc.k_cnt};")
    lines.append(f"localparam integer DEF_K_PWM = {fc.k_pwm};")
    lines.append(f"localparam integer DEF_K_PWM_FRAC = {K_PWM_FRAC};")
    lines.append(f"localparam integer DEF_HALF_PERIOD = {fc.half_period};")
    lines.append(f"localparam integer DEF_CPR_LOG2 = {fc.cpr_log2};")
    lines.append(f"localparam integer DEF_VEL_SHIFT = {fc.vel_shift};")
    lines.append("/* verilator lint_on UNUSEDPARAM */")
    with open(os.path.join(incdir, "pid_defaults.vh"), "w") as f:
        f.write("\n".join(lines) + "\n")
    return man


def make_pid_vectors(d: Design, fc: FixedConfig, hexdir: str,
                     n: int = 2000, seed: int = 1) -> list:
    """Stimulus/response files for tb_pid_core.v.

    For each case: pidvec_<name>_cfg.hex holds 10 words
      c_pr c_py c_bi c_ad c_bd c_kt u_max aw_mode tustin n_steps
    and pidvec_<name>.hex holds n_steps x 4 words: r y u_expected sat.
    All words are 24-bit two's complement.
    """
    rng = np.random.default_rng(seed)
    t = d.timing
    lim = (1 << (FMT.CW - 1)) - 1
    W = FMT.W

    def gains_kd(frac):
        g = PidGains(**{**d.inner.__dict__})
        g.Kd = frac * g.Kp * plant_constants(d.motor, d.v_max)["tau_m_s"]
        return g

    cases = []
    cases.append(("inner_be_bc", fc.inner_c, fc.v_max, 0, False))
    cases.append(("outer_be", fc.outer_c, fc.omega_max, 0, False))
    g = gains_kd(0.1)
    cq, _ = quantize_coeffs(pid_coeffs(g, t.h_in))
    cases.append(("inner_kd_bc", cq, fc.v_max, 0, False))
    g = gains_kd(0.1)
    g.integ = "tustin"
    cq, _ = quantize_coeffs(pid_coeffs(g, t.h_in))
    cases.append(("inner_kd_tustin", cq, fc.v_max, 0, True))
    cases.append(("inner_clamp", fc.inner_c, fc.v_max, 1, False))
    rnd = {k: int(rng.integers(-lim, lim + 1)) for k in COEF_NAMES}
    rnd["c_ad"] = int(rng.integers(0, lim + 1))
    cases.append(("random_extreme", rnd, (1 << (W - 1)) - 1, 0, False))
    out = []
    for name, c, umax, aw, tus in cases:
        pid = PidFixed(c, umax, aw, tus)
        # stimulus: smooth random walk with steps, plus full-range bursts
        words = []
        r = y = 0
        big = name == "random_extreme"
        for i in range(n):
            if big or rng.random() < 0.02:
                r = int(rng.integers(-(1 << (W - 1)) + 1, 1 << (W - 1)))
            else:
                r = fxp.sat(r + int(rng.normal(0, 2000)), W)
            if big:
                y = int(rng.integers(-(1 << (W - 1)) + 1, 1 << (W - 1)))
            else:
                y = fxp.sat(y + (r - y) // 16 + int(rng.normal(0, 3000)), W)
            u = pid.step(r, y)
            words += [r, y, u, int(pid.sat)]
        cfg = [c[k] for k in COEF_NAMES] + [umax, aw, int(tus), n]
        _write_hex(os.path.join(hexdir, f"pidvec_{name}_cfg.hex"), cfg, W)
        _write_hex(os.path.join(hexdir, f"pidvec_{name}.hex"), words, W)
        sats = sum(words[3::4])
        out.append((name, n, sats, pid.ovf))
    return out


def make_leaf_vectors(fc: FixedConfig, hexdir: str, n: int = 3000,
                      seed: int = 2) -> list:
    """Vectors for tb_vel_est.v and tb_pwm_gen.v (32-bit words).

    velvec.hex: n x [count, omega_expected]
    pwmvec.hex: n x [u, duty_expected]
    """
    rng = np.random.default_rng(seed)
    vel = VelEstFixed(fc.k_cnt, fc.vel_shift)
    words = []
    cnt = 0
    for i in range(n):
        if i % 500 == 499:
            cnt += int(rng.integers(-60000, 60000))     # exercise saturation
        else:
            cnt += int(rng.integers(-8, 9))
        cnt = ((cnt + (1 << 31)) % (1 << 32)) - (1 << 31)   # 32-bit wrap
        words += [cnt, vel.step(cnt)]
    # VelEstFixed computes the difference without wrap; the RTL does it in
    # CNT_W bits. They agree because the difference is saturated to 16 bits.
    _write_hex(os.path.join(hexdir, "velvec.hex"), words, 32)
    words = []
    W = FMT.W
    for i in range(n):
        if i < 64:
            u = [0, 1, -1, fc.v_max, -fc.v_max, (1 << (W - 1)) - 1,
                 -(1 << (W - 1)) + 1][i % 7]
        else:
            u = int(rng.integers(-(1 << (W - 1)) + 1, 1 << (W - 1)))
            if rng.random() < 0.7:
                u = u % (2 * fc.v_max) - fc.v_max
        words += [u, duty_from_u(u, fc.k_pwm, fc.half_period, K_PWM_FRAC)]
    _write_hex(os.path.join(hexdir, "pwmvec.hex"), words, 32)
    return [("velvec", n), ("pwmvec", n)]


CL_COLS = ("theta_ref", "theta_meas", "omega_ref", "omega_meas", "u_pwm",
           "duty")


def export_closed_loop(d: Design, sc: Scenario, log: dict, name: str,
                       hexdir: str, aw_off: bool = False):
    """Golden closed-loop trace for tb_cascaded_motor.v.

    closed_<name>_cfg.hex (8 x 56-bit): n_samples, k_ref, theta_ref (Q8.16),
        k_load, t_load (Q16.40 N*m), aw_off, theta_ref0 (Q8.16), 0
    closed_<name>.hex: n_samples x 6 x 32-bit:
        theta_ref theta_meas omega_ref omega_meas u duty
    """
    t = d.timing
    n = len(log["t_us"])
    refs = [(ts, v) for ts, v in sc.theta_ref if ts > 0]
    k_ref = int(round(refs[0][0] / t.h_in)) if refs else n + 1
    th1 = fxp.to_q(refs[0][1], FMT.Q_FRAC) if refs else 0
    th0 = fxp.to_q(_pw(sc.theta_ref, 0.0), FMT.Q_FRAC)
    loads = [(ts, v) for ts, v in sc.t_load if v != 0]
    k_load = int(round(loads[0][0] / t.h_in)) if loads else n + 1
    tl = fxp.to_q(loads[0][1], FMT.P_FRAC) if loads else 0
    assert len(refs) <= 1 and len(loads) <= 1, "TB supports one step each"
    if refs:
        assert k_ref % int(round(t.h_out / t.h_in)) == 0
    cfg = [n, k_ref, th1, k_load, tl, int(aw_off), th0, 0]
    _write_hex(os.path.join(hexdir, f"closed_{name}_cfg.hex"), cfg, FMT.PW)
    words = []
    for k in range(n):
        words += [log[c][k] for c in CL_COLS]
    _write_hex(os.path.join(hexdir, f"closed_{name}.hex"), words, 32)


def run_fixed(d: Design, outdir_img: str, outdir_res: str) -> dict:
    fc = fixed_config(d)
    print("== Fixed-point configuration")
    for name, c in (("inner", fc.inner_c), ("outer", fc.outer_c)):
        print(f"   {name}: " + " ".join(
            f"{k}={c[k]} ({c[k] / (1 << FMT.C_FRAC):.6g})" for k in COEF_NAMES))
    print(f"   v_max={fc.v_max} omega_max={fc.omega_max} K_CNT={fc.k_cnt} "
          f"K_PWM={fc.k_pwm} (Q.{K_PWM_FRAC}) half_period={fc.half_period}")
    for w in fc.warnings:
        print("   WARNING:", w)
    sc = scenarios(d)
    res = {}
    print("== Float vs fixed (bit-exact model) closed loop")
    for name, mode in (("step", None), ("disturbance", None),
                       ("saturation", "backcalc")):
        lf = simulate(d, sc[name], aw_mode=mode)
        lx_int = simulate_fixed(d, fc, sc[name], aw_mode=mode)
        lx = fixed_to_float(lx_int)
        dth = np.abs(lx["theta_meas"] - lf["theta_meas"]) * 8192
        du = np.abs(lx["u_pwm"] - lf["u_pwm"])
        res[name] = {"max_theta_diff_counts": float(dth.max()),
                     "rms_theta_diff_counts": float(np.sqrt(np.mean(dth ** 2))),
                     "max_u_diff_V": float(du.max())}
        if name == "step":
            res[name].update({f"fixed_{k}": v for k, v in
                              step_metrics(lx, 0.010, 1.0, 0.0).items()})
        if name == "disturbance":
            res[name].update({f"fixed_{k}": v for k, v in
                              disturbance_metrics(lx, 0.020).items()})
        if name == "saturation":
            res[name].update({f"fixed_{k}": v for k, v in
                              step_metrics(lx, 0.010, 20.0, 0.0).items()})
        print(f"   {name}:", {k: round(v, 4) for k, v in res[name].items()})
        write_fixed_csv(os.path.join(outdir_res, f"golden_fixed_{name}.csv"),
                        lx_int)
        export_closed_loop(d, sc[name], lx_int, name,
                           os.path.join(REPO, "sim", "hex"))
        plot_float_vs_fixed(os.path.join(outdir_img, f"phase2_{name}.png"),
                            f"{name}: float vs bit-exact fixed point", lf, lx)
    lx_off_int = simulate_fixed(d, fc, sc["saturation"], "off")
    export_closed_loop(d, sc["saturation"], lx_off_int, "saturation_off",
                       os.path.join(REPO, "sim", "hex"), aw_off=True)
    write_fixed_csv(os.path.join(outdir_res, "golden_fixed_saturation_off.csv"),
                    lx_off_int)
    lx_off = fixed_to_float(lx_off_int)
    res["saturation_off"] = step_metrics(lx_off, 0.010, 20.0, 0.0)
    hexdir = os.path.join(REPO, "sim", "hex")
    export_all(d, fc, hexdir, os.path.join(REPO, "rtl", "include"))
    vec = make_pid_vectors(d, fc, hexdir)
    make_leaf_vectors(fc, hexdir)
    print("== Exported sim/hex/* and rtl/include/pid_defaults.vh")
    for name, n, sats, ovf in vec:
        print(f"   pidvec_{name}: {n} steps, {sats} saturated, ovf={ovf}")
    res["vectors"] = vec
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--phase", default="all",
                    choices=["float", "fixed", "all"])
    ap.add_argument("--fc-inner", type=float, default=40.0,
                    help="inner-loop crossover target, Hz")
    ap.add_argument("--ratio", type=float, default=8.0,
                    help="inner/outer crossover ratio")
    ap.add_argument("--kd-inner", type=float, default=0.0,
                    help="inner Kd as a fraction of Kp*tau_m")
    ap.add_argument("--kd-outer", type=float, default=0.0,
                    help="outer Kd as a fraction of Kp/wc_inner")
    ap.add_argument("--ti-frac", type=float, default=0.5,
                    help="inner Ti as a fraction of tau_m (1 = pole cancel)")
    args = ap.parse_args()
    d = design_gains(Design(), args.fc_inner, args.ratio,
                     args.kd_inner, args.kd_outer, args.ti_frac)
    img, res = os.path.join(REPO, "docs", "img"), os.path.join(REPO, "results")
    if args.phase in ("float", "all"):
        run_float(d, img, res)
    if args.phase in ("fixed", "all"):
        run_fixed(d, img, res)


if __name__ == "__main__":
    main()
