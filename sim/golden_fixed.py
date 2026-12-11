"""Bit-exact fixed-point model of the controller datapath and testbench plant.

This is the reference the RTL must match exactly:
  PidFixed        <-> rtl/pid_core.v
  VelEstFixed     <-> rtl/vel_est.v
  duty_from_u     <-> rtl/pwm_gen.v (u -> compare count)
  PlantFixed      <-> tb/dc_motor_plant.v
  encoder_count   <-> tb/encoder_model.v + rtl/quad_decoder.v

Formats (defaults, all parameterized):
  signals       Q8.16  (W  = 24)
  coefficients  Q6.18  (CW = 24)
  product       Q14.34 (48)
  accumulator   Q18.34 (52, GUARD = 4)
  integrator    Q8.34  (42), saturated to +-u_max
  D state       Q8.16  (rounded every sample)
  plant         Q16.40 (PW = 56)
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from fxp import round_conv, sat, to_q, fits


@dataclass(frozen=True)
class Fmt:
    Q_INT: int = 8
    Q_FRAC: int = 16
    C_INT: int = 6
    C_FRAC: int = 18
    GUARD: int = 4
    P_INT: int = 16          # plant state format
    P_FRAC: int = 40

    @property
    def W(self):
        return self.Q_INT + self.Q_FRAC

    @property
    def CW(self):
        return self.C_INT + self.C_FRAC

    @property
    def PROD_W(self):
        return self.W + self.CW

    @property
    def ACC_W(self):
        return self.PROD_W + self.GUARD

    @property
    def I_W(self):
        return self.Q_INT + self.Q_FRAC + self.C_FRAC

    @property
    def PW(self):
        return self.P_INT + self.P_FRAC


FMT = Fmt()
COEF_NAMES = ("c_pr", "c_py", "c_bi", "c_ad", "c_bd", "c_kt")


def quantize_coeffs(c: dict, fmt: Fmt = FMT, tol: float = 1e-3) -> tuple[dict, list]:
    """Quantize float coefficients to Q(C_INT).(C_FRAC).

    Returns the integer coefficients and a list of warning strings for any
    coefficient that overflows or whose relative error exceeds `tol`.
    """
    q, warn = {}, []
    lim = (1 << (fmt.CW - 1)) - 1
    for k in COEF_NAMES:
        x = to_q(c[k], fmt.C_FRAC)
        if abs(x) > lim:
            warn.append(f"{k}={c[k]:.6g} overflows Q{fmt.C_INT}.{fmt.C_FRAC}")
            x = lim if x > 0 else -lim
        if c[k] != 0:
            rel = abs(x / (1 << fmt.C_FRAC) - c[k]) / abs(c[k])
            if rel > tol:
                warn.append(f"{k}={c[k]:.6g} quantizes with {rel * 100:.3f}% error")
        q[k] = x
    return q, warn


class PidFixed:
    """Integer model of pid_core.v. One call to step() = one start pulse."""

    def __init__(self, coeffs: dict, u_max: int, aw_mode: int = 0,
                 tustin: bool = False, fmt: Fmt = FMT):
        self.c = dict(coeffs)
        self.u_max = u_max                 # Q8.16, positive
        self.aw_mode = aw_mode             # 0 back-calculation, 1 clamp
        self.tustin = tustin
        self.f = fmt
        self.reset()

    def reset(self):
        self.I = 0          # Q8.34
        self.D = 0          # Q8.16
        self.y_prev = 0
        self.e_prev = 0
        self.sat = False
        self.ovf = False

    def step(self, r: int, y: int) -> int:
        f, c = self.f, self.c
        W, ACC = f.W, f.ACC_W
        # cycle 0: error terms, each saturated back to W bits
        e = sat(r - y, W)
        dy = sat(y - self.y_prev, W)
        eps = sat(e + self.e_prev, W) if self.tustin else e
        # cycles 1-5: five products (exact, PROD_W bits)
        p1 = c["c_pr"] * r
        p2 = c["c_py"] * y
        p3 = c["c_ad"] * self.D
        p4 = c["c_bd"] * dy
        p5 = c["c_bi"] * eps
        acc_v = p1 - p2                           # P, Q.34
        acc_d = p3 - p4                           # D, Q.34 full precision
        I_lim = self.u_max << f.C_FRAC            # u_max aligned to Q.34
        I_minus = self.I + p5
        v = acc_v + I_minus + acc_d               # Q.34
        if not fits(v, ACC):
            self.ovf = True
            v = sat(v, ACC)
        self.D = sat(round_conv(acc_d, f.C_FRAC), W)
        # cycle 9: round to Q.16, saturate to W, clamp to +-u_max
        v16 = round_conv(v, f.C_FRAC)
        vs = sat(v16, W)
        u = max(-self.u_max, min(self.u_max, vs))
        self.sat = u != v16
        # cycles 10-12: anti-windup
        if self.aw_mode == 0:
            diff = sat(u - v16, W)
            I_new = I_minus + c["c_kt"] * diff
        else:
            hold = self.sat and ((e > 0 and v16 > 0) or (e < 0 and v16 < 0))
            I_new = self.I if hold else I_minus
        self.I = max(-I_lim, min(I_lim, I_new))
        self.y_prev = y
        self.e_prev = e
        return u


class VelEstFixed:
    """Integer model of vel_est.v.

    w_raw = delta_count * K_CNT, with K_CNT = f_inner / cpr in Q.16
    (10000 / 8192 * 2^16 = 80000 exactly), then a shift-only IIR kept with
    SHIFT extra fraction bits so its DC gain is exactly 1:
        acc += w_raw - (acc >>> k);  w = acc >>> k
    """

    def __init__(self, k_cnt: int, shift: int, fmt: Fmt = FMT):
        self.k_cnt = k_cnt
        self.k = shift
        self.f = fmt
        self.reset()

    def reset(self):
        self.acc = 0
        self.cnt_prev = 0
        self.w = 0

    def step(self, count: int) -> int:
        dc = count - self.cnt_prev
        self.cnt_prev = count
        w_raw = sat(dc * self.k_cnt, self.f.W)
        self.acc = self.acc + w_raw - (self.acc >> self.k)
        self.w = sat(self.acc >> self.k, self.f.W)
        return self.w


def theta_from_count(count: int, cpr_log2: int, fmt: Fmt = FMT) -> int:
    """Encoder count -> Q8.16 rev (exact shift because cpr is 2^13)."""
    sh = fmt.Q_FRAC - cpr_log2
    return sat(count << sh if sh >= 0 else count >> -sh, fmt.W)


def pwm_k(v_bus: float, half_period: int, kfrac: int = 8) -> int:
    """Duty scale K_PWM = half_period / v_bus in Q.kfrac (counts per volt)."""
    return int(round(half_period / v_bus * (1 << kfrac)))


def duty_from_u(u: int, k_pwm: int, half_period: int, kfrac: int = 8,
                fmt: Fmt = FMT) -> int:
    """Signed compare count in [-half_period, half_period]."""
    d = round_conv(u * k_pwm, fmt.Q_FRAC + kfrac)
    return max(-half_period, min(half_period, d))


class PlantFixed:
    """Integer model of tb/dc_motor_plant.v.

    x[n+1] = round(Ad x[n] + Bv * duty + Bt * T_load)   (Q16.40)
    Bv already includes the volts-per-count step v_bus / half_period, so the
    plant input is the integer duty count, exactly as the RTL drives it.
    """

    def __init__(self, Ad, Bd, v_bus: float, half_period: int,
                 fmt: Fmt = FMT):
        F = fmt.P_FRAC
        self.f = fmt
        self.Ad = [[to_q(float(Ad[i][j]), F) for j in range(3)] for i in range(3)]
        vstep = v_bus / half_period
        self.Bv = [to_q(float(Bd[i][0]) * vstep, F) for i in range(3)]
        self.Bt = [to_q(float(Bd[i][1]), F) for i in range(3)]
        self.x = [0, 0, 0]

    def tload_q(self, t_nm: float) -> int:
        return to_q(t_nm, self.f.P_FRAC)

    def step(self, duty: int, tl_q: int):
        F, PW = self.f.P_FRAC, self.f.PW
        new = []
        for i in range(3):
            s = (self.Ad[i][0] * self.x[0] + self.Ad[i][1] * self.x[1]
                 + self.Ad[i][2] * self.x[2])
            s += (self.Bv[i] << F) * duty     # Bv*duty kept at Q.80
            s += self.Bt[i] * tl_q
            new.append(sat(round_conv(s, F), PW))
        self.x = new

    def count(self, cpr_log2: int) -> int:
        """floor(theta * cpr): theta is x[2] in Q.40."""
        return self.x[2] >> (self.f.P_FRAC - cpr_log2)

    def as_float(self):
        F = float(1 << self.f.P_FRAC)
        return [v / F for v in self.x]
