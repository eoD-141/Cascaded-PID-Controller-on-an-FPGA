#!/usr/bin/env python3
"""Overlay the RTL closed-loop CSVs on the golden model.

    python sim/compare_csv.py [scenario ...]

For each scenario it reads results/rtl_<name>.csv (written by
tb_cascaded_motor.v) and results/golden_fixed_<name>.csv (bit-exact
golden model), reports how many samples differ and the max/RMS error per
signal in physical units, and saves docs/img/rtl_vs_golden_<name>.png
with the float model overlaid as well.
"""

from __future__ import annotations

import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)

COLS = ["theta_ref", "theta_meas", "omega_ref", "omega_meas", "u_pwm"]
UNITS = {"theta_ref": "rev", "theta_meas": "rev", "omega_ref": "rev/s",
         "omega_meas": "rev/s", "u_pwm": "V"}


def load(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([int(r[k]) for r in rows]) for k in rows[0]}


def compare(name: str) -> bool:
    rtl_p = os.path.join(REPO, "results", f"rtl_{name}.csv")
    gold_p = os.path.join(REPO, "results", f"golden_fixed_{name}.csv")
    if not os.path.exists(rtl_p):
        print(f"{name}: no RTL log ({rtl_p}); run tb_cascaded_motor first")
        return False
    r, g = load(rtl_p), load(gold_p)
    n = min(len(r["t_us"]), len(g["t_us"]))
    if len(r["t_us"]) != len(g["t_us"]):
        print(f"{name}: length differs (rtl {len(r['t_us'])}, golden {len(g['t_us'])})")
    diff_rows = int(np.sum(np.any(np.stack([r[c][:n] != g[c][:n] for c in COLS + ["duty"]]), axis=0)))
    print(f"{name}: {n} samples, {diff_rows} differ from the bit-exact golden model")
    for c in COLS:
        e = (r[c][:n] - g[c][:n]) / 65536.0
        print(f"    {c:11s} max |err| {np.max(np.abs(e)):.3g} {UNITS[c]}, "
              f"rms {np.sqrt(np.mean(e ** 2)):.3g} {UNITS[c]}")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import dc_motor_cascaded_pid as gm
        d = gm.design_gains(gm.Design())
        sc = gm.scenarios(d)
        base = "saturation" if name.startswith("saturation") else name
        lf = gm.simulate(d, sc[base], aw_mode="off" if name.endswith("_off") else None) \
            if base in sc else None
        t = r["t_us"][:n] / 1e3
        fig, ax = plt.subplots(3, 1, figsize=(9, 8), sharex=True)
        for a, c, lbl in ((ax[0], "theta_meas", "position (rev)"),
                          (ax[1], "omega_meas", "velocity (rev/s)"),
                          (ax[2], "u_pwm", "voltage (V)")):
            if lf is not None:
                a.plot(lf["t"][:n] * 1e3, lf[c][:n], color="0.6", lw=3, label="float model")
            a.plot(t, g[c][:n] / 65536.0, label="golden fixed")
            a.plot(t, r[c][:n] / 65536.0, "--", label="RTL (testbench)")
            a.set_ylabel(lbl)
            a.grid(True, alpha=0.3)
            a.legend(fontsize=8)
        ax[0].plot(t, r["theta_ref"][:n] / 65536.0, "k:", label="theta_ref")
        ax[2].set_xlabel("time (ms)")
        ax[0].set_title(f"{name}: RTL vs golden model ({diff_rows} differing samples)")
        fig.tight_layout()
        out = os.path.join(REPO, "docs", "img", f"rtl_vs_golden_{name}.png")
        fig.savefig(out, dpi=120)
        plt.close(fig)
        print(f"    plot: {os.path.relpath(out, REPO)}")
    except ImportError:
        pass
    return diff_rows == 0


def main():
    names = sys.argv[1:] or ["step", "disturbance", "saturation", "saturation_off"]
    ok = all([compare(n) for n in names])
    print("ALL MATCH" if ok else "DIFFERENCES FOUND")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
