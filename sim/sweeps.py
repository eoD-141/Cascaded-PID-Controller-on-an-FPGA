#!/usr/bin/env python3
"""Word-length and anti-windup sweeps on the bit-exact model.

These are studies of the chosen parameters. Nothing here changes the RTL, the
exported .hex files or pid_defaults.vh.

  --study word   signal fraction, coefficient fraction and integer bits
  --study tt     back-calculation time constant Tt of the inner loop

Word length is judged against the same integer model run with far more
fraction bits (REF), so encoder and PWM quantization are identical on both
sides and only the datapath width differs. Two views are reported:

  replay       the encoder counts recorded from the REF closed loop are fed to
               each format open loop, and u is compared sample by sample. This
               isolates arithmetic error.
  closed loop  each format runs its own closed loop; the encoder count is
               compared with the REF run.

Outputs: results/sweep_wordlength.csv, results/sweep_tt.csv and
docs/img/sweep_wordlength.png, docs/img/sweep_tt.png.
"""

from __future__ import annotations

import argparse
import csv
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import dc_motor_cascaded_pid as gm
import fxp
from golden_fixed import (FMT, Fmt, PidFixed, VelEstFixed, quantize_coeffs,
                          theta_from_count)

REPO = gm.REPO
RES = os.path.join(REPO, "results")
IMG = os.path.join(REPO, "docs", "img")
REF = Fmt(Q_INT=8, Q_FRAC=32, C_INT=6, C_FRAC=40)
PWM_LSB = 12.0 / 1250                    # V per duty count
SCEN = ("step", "disturbance", "saturation")
KD_FRAC = 0.1                            # derivative case, as in pidvec_*_kd_*

T_STEP = 0.010                           # reference step time, s
OMEGA_MAX = 50.0


def design(kd=0.0, **kw):
    return gm.design_gains(gm.Design(), kd_inner_frac=kd, **kw)


# --------------------------------------------------------------------------
# Word length
# --------------------------------------------------------------------------
def replay(d, fmt, counts, theta_ref):
    """Controller output (V) for a recorded encoder-count sequence."""
    t = d.timing
    fc = gm.fixed_config(d, fmt)
    pin = PidFixed(fc.inner_c, fc.v_max, 0, False, fmt)
    pout = PidFixed(fc.outer_c, fc.omega_max, 0, False, fmt)
    vel = VelEstFixed(fc.k_cnt, fc.vel_shift, fmt)
    ratio = int(round(t.h_out / t.h_in))
    u = np.zeros(len(counts))
    w_ref = 0
    for k, (cnt, r) in enumerate(zip(counts, theta_ref)):
        th = theta_from_count(cnt, fc.cpr_log2, fmt)
        w = vel.step(cnt)
        if k % ratio == 0:
            w_ref = pout.step(fxp.sat(fxp.to_q(r, fmt.Q_FRAC), fmt.W), th)
        u[k] = fxp.from_q(pin.step(w_ref, w), fmt.Q_FRAC)
    return u


def reference():
    """REF closed-loop runs and REF replays, shared by every format."""
    out = {}
    for kd in (0.0, KD_FRAC):
        d = design(kd)
        fc = gm.fixed_config(d, REF)
        for name in SCEN:
            log = gm.simulate_fixed(d, fc, gm.scenarios(d)[name], fmt=REF)
            r = [fxp.from_q(x, REF.Q_FRAC) for x in log["theta_ref"]]
            u = np.array(log["u_pwm"]) / 2.0 ** REF.Q_FRAC
            assert np.array_equal(replay(d, REF, log["count"], r), u)
            out[kd, name] = (log["count"], r, u)
    return out


def _coef_err(d, fmt):
    """Worst relative coefficient error over both loops, percent."""
    worst = 0.0
    for g, h in ((d.inner, d.timing.h_in), (d.outer, d.timing.h_out)):
        c = gm.pid_coeffs(g, h)
        q, _ = quantize_coeffs(c, fmt)
        for k, x in q.items():
            if c[k]:
                worst = max(worst, abs(fxp.from_q(x, fmt.C_FRAC) / c[k] - 1))
    return 100 * worst


def eval_format(args):
    axis, fmt, ref = args
    d = design()
    fc = gm.fixed_config(d, fmt)
    row = {"axis": axis, "signal": f"Q{fmt.Q_INT}.{fmt.Q_FRAC}",
           "coef": f"Q{fmt.C_INT}.{fmt.C_FRAC}", "W": fmt.W, "CW": fmt.CW,
           "coef_err_pct": _coef_err(d, fmt)}
    dc_max = 0
    for name in SCEN:
        counts, r, u_ref = ref[0.0, name]
        row[f"replay_du_{name}_V"] = float(
            np.max(np.abs(replay(d, fmt, counts, r) - u_ref)))
        log = gm.simulate_fixed(d, fc, gm.scenarios(d)[name], fmt=fmt)
        dc = np.abs(np.array(log["count"]) - np.array(counts))
        row[f"dcount_{name}"] = int(dc.max())
        dc_max = max(dc_max, row[f"dcount_{name}"])
        lx = gm.fixed_to_float(log, fmt)
        # metrics on the true encoder count, not on the format's own rounding
        lx["theta_meas"] = np.array(log["count"]) / d.timing.cpr
        if name == "step":
            m = gm.step_metrics(lx, T_STEP, 1.0, 0.0)
            row["step_settling_ms"] = m["settling_s"] * 1e3
            row["step_final_err_counts"] = m["sse_counts"]
        elif name == "disturbance":
            m = gm.disturbance_metrics(lx, 0.020)
            row["dist_peak_counts"] = m["peak_dev_counts"]
            row["dist_final_err_counts"] = m["final_err_counts"]
        else:
            w = np.array(log["omega_true"]) / 2.0 ** fmt.P_FRAC
            row["sat_peak_omega"] = float(w.max())
            row["sat_final_err_counts"] = gm.step_metrics(
                lx, T_STEP, 20.0, 0.0)["sse_counts"]
    dk = design(KD_FRAC)
    row["replay_du_kd_V"] = max(
        float(np.max(np.abs(replay(dk, fmt, *ref[KD_FRAC, n][:2])
                            - ref[KD_FRAC, n][2]))) for n in SCEN)
    row["replay_du_max_V"] = max(row[f"replay_du_{n}_V"] for n in SCEN)
    row["dcount_max"] = dc_max
    return row


def word_formats():
    # K_CNT = 625/512 needs at least 9 fraction bits to be exact
    out = [("signal_frac", Fmt(Q_FRAC=n)) for n in range(9, 23)]
    out += [("coef_frac", Fmt(C_FRAC=n)) for n in range(8, 25)]
    out += [("signal_int", Fmt(Q_INT=n)) for n in range(5, 10)]
    out += [("coef_int", Fmt(C_INT=n)) for n in range(4, 9)]
    # same 24-bit coefficient width, binary point moved
    out += [("coef_24bit", Fmt(C_INT=n, C_FRAC=24 - n)) for n in range(4, 11)]
    # both fractions together, because one-at-a-time sweeps hide interaction;
    # Q8.19 x Q6.21 is 27 x 27, the largest single Cyclone V DSP multiply
    out += [("both_frac", Fmt(Q_FRAC=n, C_FRAC=n + 2)) for n in range(10, 20)]
    return out


# --------------------------------------------------------------------------
# Anti-windup time constant
# --------------------------------------------------------------------------
TT_MS = (0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.443, 12.0,
         16.885, 33.77, 100.0)


def tt_scenarios(d):
    ts = gm.plant_constants(d.motor, d.v_max)["stall_torque_Nm"]
    return {
        # long slew at omega_max (testbench scenario 2)
        "slew": gm.scenarios(d)["saturation"],
        # reversal at full speed: 100 rev/s velocity-reference jump
        "reversal": gm.Scenario("reversal", 0.80,
                                [(0.0, 0.0), (T_STEP, 20.0), (0.2, 0.0)], []),
        # hold position, 50 ms load above stall torque, then released
        "overload": gm.Scenario("overload", 0.50, [(0.0, 0.0)],
                                [(0.020, 1.2 * ts), (0.070, 0.0)]),
    }


def _settle_ms(t, w, t0, t1, target, band=0.02):
    """Time after t0 until w stays within band of target, up to t1."""
    sel = (t >= t0) & (t < t1)
    bad = np.where(np.abs(w[sel] - target) > band * abs(target))[0]
    if not bad.size:
        return 0.0
    if bad[-1] + 1 >= sel.sum():
        return float("nan")
    return float((t[sel][bad[-1] + 1] - t0) * 1e3)


def eval_tt(args):
    mode, tt_ms = args
    d = design() if tt_ms is None else design(tt_inner=tt_ms * 1e-3)
    fc = gm.fixed_config(d)
    row = {"aw_mode": mode, "Tt_ms": "" if tt_ms is None else tt_ms,
           "c_kt": fc.inner_c["c_kt"] if mode == "backcalc" else 0}
    traces = {}
    for name, sc in tt_scenarios(d).items():
        log = gm.simulate_fixed(d, fc, sc, mode)
        t = np.array(log["t_us"]) * 1e-6
        w = np.array(log["omega_true"]) / 2.0 ** FMT.P_FRAC
        cnt = np.array(log["count"])
        err = (cnt - np.array(log["theta_ref"]) / 8.0)     # counts
        row[f"{name}_sat_ms"] = sum(log["sat_in"]) * d.timing.h_in * 1e3
        row[f"{name}_I_peak_V"] = float(
            np.max(np.abs(log["I_in"])) / 2.0 ** (FMT.Q_FRAC + FMT.C_FRAC))
        row[f"{name}_final_err_counts"] = float(
            np.max(np.abs(err[t >= t[-1] - 0.02])))
        if name == "slew":
            row["slew_peak_omega"] = float(w[t < 0.15].max())
            row["slew_omega_settle_ms"] = _settle_ms(t, w, T_STEP, 0.3,
                                                     OMEGA_MAX)
            row["slew_theta_settle_ms"] = gm.step_metrics(
                {"t": t, "theta_meas": cnt / d.timing.cpr},
                T_STEP, 20.0, 0.0)["settling_s"] * 1e3
        elif name == "reversal":
            back = t >= 0.2
            row["reversal_peak_omega"] = float(-w[back].min())
            row["reversal_omega_settle_ms"] = _settle_ms(t, w, 0.2, 0.3,
                                                         -OMEGA_MAX)
        else:
            rel = t >= 0.070
            row["overload_peak_counts"] = float(np.abs(err).max())
            row["overload_overshoot_counts"] = float(max(0.0, err[rel].max()))
            late = np.where(np.abs(err[rel]) > 82)[0]   # 0.01 rev
            row["overload_recovery_ms"] = float((late[-1] + 1) * d.timing.h_in
                                                * 1e3) if late.size else 0.0
        traces[name] = (t, w, err)
    return row, traces


# --------------------------------------------------------------------------
# Output
# --------------------------------------------------------------------------
def write_rows(path, rows):
    with open(path, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        wr.writeheader()
        for r in rows:
            wr.writerow({k: f"{v:.6g}" if isinstance(v, float) else v
                         for k, v in r.items()})


INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"


def _axes(n, size):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED,
                         "ytick.color": MUTED, "axes.titlesize": 10})
    fig, ax = plt.subplots(1, n, figsize=size)
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
        a.grid(True, color=GRID, lw=0.6)
        a.set_axisbelow(True)
    return plt, fig, ax


def plot_word(path, rows):
    plt, fig, ax = _axes(2, (10, 4.2))
    for a, axis, col, chosen, title in (
            (ax[0], "signal_frac", "signal", FMT.Q_FRAC,
             "Signal fraction bits (coefficients Q6.18)"),
            (ax[1], "coef_frac", "coef", FMT.C_FRAC,
             "Coefficient fraction bits (signals Q8.16)")):
        rs = [r for r in rows if r["axis"] == axis]
        x = [int(r[col].split(".")[1]) for r in rs]
        for key, c, mk, lbl in (
                ("replay_du_max_V", BLUE, "o", "default gains (Kd = 0)"),
                ("replay_du_kd_V", ORANGE, "s", "derivative on")):
            a.semilogy(x, [r[key] * 1e3 for r in rs], color=c, lw=2,
                       marker=mk, ms=5, label=lbl)
        a.axhline(PWM_LSB * 1e3, color=MUTED, lw=1, ls="--")
        a.text(x[-1], PWM_LSB * 1e3 * 1.15, "one PWM step, 9.6 mV",
               ha="right", va="bottom", color=MUTED, fontsize=8)
        a.axvline(chosen, color=MUTED, lw=1)
        a.text(chosen + 0.2, 1500, f"used: {chosen}", color=INK, fontsize=8)
        a.set_ylim(1e-2, 3000)
        a.set_xticks(x[::2])
        a.set_title(title, loc="left", color=INK)
        a.set_xlabel("fraction bits")
    ax[0].set_ylabel("largest error in u (mV, log scale)")
    ax[1].legend(frameon=False, fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_tt(path, res):
    plt, fig, ax = _axes(3, (13, 4.2))
    bc = [r for r, _ in res if r["aw_mode"] == "backcalc"]
    x = [r["Tt_ms"] for r in bc]
    for a, suffix, yl, title in (
            (ax[0], "peak_omega", "rev/s", "Peak speed (limit 50 rev/s)"),
            (ax[1], "omega_settle_ms", "ms",
             "Time to stay within 2 % of 50 rev/s")):
        for name, c, mk, lbl in (("slew", BLUE, "o", "0 to 20 rev step"),
                                 ("reversal", ORANGE, "s",
                                  "reversal at full speed")):
            a.semilogx(x, [r[f"{name}_{suffix}"] for r in bc], color=c, lw=2,
                       marker=mk, ms=5, label=lbl)
        a.axvline(2.0, color=MUTED, lw=1)
        a.text(2.1, 0.97, "used: 2 ms", color=INK, fontsize=8,
               transform=a.get_xaxis_transform())
        a.set_xticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
        a.set_xlabel("Tt (ms, log scale)")
        a.set_ylabel(yl)
        a.set_title(title, loc="left", color=INK)
    ax[0].legend(frameon=False, fontsize=8, loc="center left")
    ax[1].set_ylim(0, None)
    for tt, c, ls in ((2.0, BLUE, "-"), (6.0, ORANGE, "-"),
                      (16.885, AQUA, "--")):
        t, w, _ = next(tr["slew"] for r, tr in res if r["Tt_ms"] == tt)
        ax[2].plot((t - T_STEP) * 1e3, w, color=c, lw=2, ls=ls,
                   label=f"Tt = {tt:.3g} ms")
    ax[2].set_xlim(10, 80)
    ax[2].set_ylim(42, 54)
    ax[2].axhline(OMEGA_MAX, color=MUTED, lw=1)
    ax[2].legend(frameon=False, fontsize=8, loc="lower right")
    ax[2].set_xlabel("time after the 0 to 20 rev step (ms)")
    ax[2].set_ylabel("rev/s")
    ax[2].set_title("Speed reaching the 50 rev/s limit", loc="left", color=INK)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def check_baseline():
    """The sweep's default point must be the design that ships."""
    d = design()
    log = gm.simulate_fixed(d, gm.fixed_config(d), gm.scenarios(d)["saturation"])
    with open(os.path.join(RES, "golden_fixed_saturation.csv")) as f:
        for k, row in enumerate(csv.DictReader(f)):
            for key, val in row.items():
                assert int(val) == log[key][k], (k, key)
    print("baseline matches results/golden_fixed_saturation.csv")


def run_word(ex):
    ref = reference()
    rows = list(ex.map(eval_format, [(a, f, ref) for a, f in word_formats()]))
    write_rows(os.path.join(RES, "sweep_wordlength.csv"), rows)
    plot_word(os.path.join(IMG, "sweep_wordlength.png"), rows)
    for r in rows:
        print(f"{r['axis']:12s} {r['signal']:6s} {r['coef']:6s}"
              f" coef_err={r['coef_err_pct']:.3g}%"
              f" replay_du={r['replay_du_max_V']:.3g} V"
              f" (Kd>0: {r['replay_du_kd_V']:.3g})"
              f" dcount={r['dcount_step']}/{r['dcount_disturbance']}/{r['dcount_saturation']}"
              f" settle={r['step_settling_ms']:.1f} ms"
              f" err={r['step_final_err_counts']:.1f}/{r['dist_final_err_counts']:.1f}/{r['sat_final_err_counts']:.1f}"
              f" dist={r['dist_peak_counts']:.0f} wpk={r['sat_peak_omega']:.2f}")
    return rows


def run_tt(ex):
    cases = [("backcalc", x) for x in TT_MS] + [("clamp", None), ("off", None)]
    res = list(ex.map(eval_tt, cases))
    rows = [r for r, _ in res]
    write_rows(os.path.join(RES, "sweep_tt.csv"), rows)
    plot_tt(os.path.join(IMG, "sweep_tt.png"), res)
    for r in rows:
        print(" ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}"
                       for k, v in r.items()))
    return res


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--study", default="all", choices=["word", "tt", "all"])
    args = ap.parse_args()
    check_baseline()
    with ProcessPoolExecutor() as ex:
        if args.study in ("word", "all"):
            run_word(ex)
        if args.study in ("tt", "all"):
            run_tt(ex)


if __name__ == "__main__":
    main()
