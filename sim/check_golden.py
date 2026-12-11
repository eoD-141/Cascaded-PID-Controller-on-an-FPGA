#!/usr/bin/env python3
"""Self-checks for the golden model and its exported files.

1. fxp rounding/saturation self-test (exhaustive on small widths)
2. every pidvec_*.hex replays bit-exactly from its *_cfg.hex
3. fixed-point plant tracks the float ZOH plant open-loop
4. fixed PID tracks the float PID on the same small-signal stimulus
5. gains_*.hex match rtl/include/pid_defaults.vh
"""

from __future__ import annotations

import glob
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import fxp  # noqa: E402
import dc_motor_cascaded_pid as gm  # noqa: E402
from golden_fixed import FMT, COEF_NAMES, PidFixed, PlantFixed  # noqa: E402

HEX = os.path.join(HERE, "hex")
REPO = os.path.dirname(HERE)


def read_hex(path, w):
    with open(path) as f:
        return [fxp.from_hex(line.strip(), w) for line in f if line.strip()]


def check_vectors():
    n_files = 0
    for cfg_path in sorted(glob.glob(os.path.join(HEX, "pidvec_*_cfg.hex"))):
        cfg = read_hex(cfg_path, FMT.W)
        c = dict(zip(COEF_NAMES, cfg[:6]))
        umax, aw, tus, n = cfg[6:10]
        vec = read_hex(cfg_path.replace("_cfg.hex", ".hex"), FMT.W)
        assert len(vec) == 4 * n, cfg_path
        pid = PidFixed(c, umax, aw, bool(tus))
        for i in range(n):
            r, y, u_exp, s_exp = vec[4 * i: 4 * i + 4]
            u = pid.step(r, y)
            assert u == u_exp and int(pid.sat) == s_exp, (cfg_path, i)
        n_files += 1
    assert n_files >= 6
    return f"{n_files} vector files replay bit-exactly"


def check_plant():
    d = gm.design_gains(gm.Design())
    h = d.timing.t_load
    Ad, Bd = gm.plant_zoh(d.motor, h)
    hp = d.timing.pwm_steps
    pf = PlantFixed(Ad, Bd, d.v_max, hp)
    x = np.zeros(3)
    duty = 600                         # 600/1250 * 12 V = 5.76 V
    tl = 0.01
    tlq = pf.tload_q(tl)
    worst = np.zeros(3)
    for _ in range(8000):              # 0.2 s
        x = Ad @ x + Bd @ np.array([duty / hp * d.v_max, tl])
        pf.step(duty, tlq)
        worst = np.maximum(worst, np.abs(np.array(pf.as_float()) - x))
    assert worst[1] < 1e-6 and worst[2] < 1e-6, worst
    return (f"fixed plant vs float after 0.2 s: max |di|={worst[0]:.2e} A, "
            f"|dw|={worst[1]:.2e} rev/s, |dtheta|={worst[2]:.2e} rev")


def check_pid_vs_float():
    d = gm.design_gains(gm.Design())
    g = gm.PidGains(**{**d.inner.__dict__})
    g.Kd = 0.1 * g.Kp * 0.0168851
    h = d.timing.h_in
    pfl = gm.PidFloat(g, h)
    cq, _ = gm.quantize_coeffs(gm.pid_coeffs(g, h))
    pfx = PidFixed(cq, fxp.to_q(g.u_max, 16), 0, False)
    rng = np.random.default_rng(3)
    worst = 0.0
    r = y = 0.0
    pfl.y_prev = 0.0
    for _ in range(3000):
        r += rng.normal(0, 0.5)
        y += (r - y) * 0.05 + rng.normal(0, 0.2)
        rq, yq = fxp.to_q(r, 16), fxp.to_q(y, 16)
        uf = pfl.step(rq / 65536, yq / 65536)
        ux = pfx.step(rq, yq) / 65536
        worst = max(worst, abs(uf - ux))
    assert worst < 5e-3, worst
    return f"fixed PID vs float PID (Kd>0, saturating): max |du| = {worst:.2e} V"


def check_defaults():
    vh = open(os.path.join(REPO, "rtl", "include", "pid_defaults.vh")).read()
    for loop, f in (("IN", "gains_inner.hex"), ("OUT", "gains_outer.hex")):
        vals = read_hex(os.path.join(HEX, f), FMT.CW)
        for k, v in zip(COEF_NAMES, vals):
            m = re.search(rf"DEF_{loop}_{k.upper()} = (-?)\d+'sd(\d+);", vh)
            assert m, (loop, k)
            assert (-1 if m.group(1) else 1) * int(m.group(2)) == v, (loop, k)
    return "pid_defaults.vh matches gains_*.hex"


def main():
    fxp._selftest()
    print("ok  fxp rounding/saturation self-test")
    for fn in (check_vectors, check_plant, check_pid_vs_float, check_defaults):
        print("ok ", fn())
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
