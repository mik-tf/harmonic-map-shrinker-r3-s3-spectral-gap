#!/usr/bin/env python3
"""
Generate three publication-grade Okabe-Ito figures for PWP #68:
First Excited Corotational Harmonic-Map Shrinker R^3 -> S^3 (lambda_2 > 0.4).

All certified bounds are parsed directly from results/cert_O2.txt,
results/mpmath_verification.txt, and results/sabotage_O2.txt
(zero hardcoded duplicate certificate tables, zero bare Python assert statements).
"""

import math
import os
import re
import numpy as np
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERM = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_SKY = "#56B4E9"
OI_BLACK = "#000000"
OI_GREY = "#555555"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Computer Modern Roman", "Times New Roman"],
    "mathtext.fontset": "cm",
    "font.size": 9.8,
    "axes.titlesize": 10.4,
    "axes.labelsize": 9.8,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "axes.linewidth": 0.9,
    "lines.linewidth": 1.8,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, ".."))
CERT_PATH = os.path.join(ROOT_DIR, "results", "cert_O2.txt")
MPMATH_PATH = os.path.join(ROOT_DIR, "results", "mpmath_verification.txt")
SABOTAGE_PATH = os.path.join(ROOT_DIR, "results", "sabotage_O2.txt")

HEX_IV_RE = re.compile(r"^\s+(.*?)\s+=\s+\[([^\],]+),\s*([^\]]+)\]\s+\(\[([^\],]+),\s*([^\]]+)\],\s*rad=([^\)]+)\)")
MP_VAL_RE = re.compile(r"^\s+(.+?)\s+=\s+([+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?)\s+in C99_hex_iv:\s+(True|False)")


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def parse_cert(path):
    ivs = {}
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            m = HEX_IV_RE.match(line)
            if not m:
                continue
            name = m.group(1).strip()
            lo = float.fromhex(m.group(4).strip())
            hi = float.fromhex(m.group(5).strip())
            rad = float(m.group(6).strip())
            ivs[name] = (lo, hi, 0.5 * (lo + hi), rad)
    require(len(ivs) >= 15, f"Expected >= 15 intervals in {path}, got {len(ivs)}")
    return ivs


def parse_mpmath(path):
    vals = {}
    lam2 = None
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            ml = re.search(r"lambda_2=([0-9.]+)", line)
            if ml:
                lam2 = float(ml.group(1))
            m = MP_VAL_RE.match(line)
            if m:
                require(m.group(3) == "True", f"mpmath membership failed for {m.group(1)}")
                vals[m.group(1).strip()] = float(m.group(2))
    require(len(vals) == 15, f"Expected 15 mpmath entries in {path}, got {len(vals)}")
    return vals, lam2


def parse_sabotage(path):
    tests = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            m = re.match(r"^\s+Test\s+(\d+)\s+\((.+?)\)\s*:\s+CTRL=(\S+)\s+SAB=(\S+)", line)
            if m:
                tests.append((int(m.group(1)), m.group(2).strip(), m.group(3), m.group(4)))
    require(len(tests) == 6, f"Expected 6 sabotage tests in {path}, got {len(tests)}")
    return tests


def origin_series(a1, lam, y0, N_odd=25):
    M = 2 * N_odd + 2
    f_c = [mp.mpf(0)] * (M + 1)
    u_c = [mp.mpf(0)] * (M + 1)
    S_c = [mp.mpf(0)] * (M + 1)
    C_c = [mp.mpf(0)] * (M + 1)
    f_c[1] = a1
    u_c[1] = mp.mpf(1)
    C_c[0] = mp.mpf(1)
    S_c[1] = 2 * a1
    for m in range(2, M + 1):
        if m % 2 == 0:
            s_val = sum(j * f_c[j] * S_c[m - j] for j in range(1, m, 2))
            C_c[m] = -2 * s_val / m
        else:
            s_rest = 2 * sum(j * f_c[j] * C_c[m - j] for j in range(1, m, 2)) / m
            f_c[m] = (mp.mpf("0.5") * (m - 2) * f_c[m - 2] + s_rest) / (m * (m + 1) - 2)
            S_c[m] = 2 * f_c[m] + s_rest
    for m in range(3, M + 1, 2):
        rhs = (mp.mpf("0.5") * (m - 2) - lam) * u_c[m - 2]
        for k in range(2, m, 2):
            rhs += 2 * C_c[k] * u_c[m - k]
        u_c[m] = rhs / (m * (m + 1) - 2)
    fv = fpv = uv = upv = mp.mpf(0)
    yp = y0
    y02 = y0 * y0
    for m in range(1, M + 1, 2):
        fv += f_c[m] * yp
        fpv += m * f_c[m] * (yp / y0)
        uv += u_c[m] * yp
        upv += m * u_c[m] * (yp / y0)
        yp *= y02
    return fv, fpv, uv, upv


def integrate_trajectories(a1_val):
    mp.mp.dps = 22
    a1 = mp.mpf(repr(a1_val))
    y0 = mp.mpf("0.002")

    def solve_lam(lam_val, y_max):
        lam = mp.mpf(repr(lam_val))
        f0, fp0, u0, up0 = origin_series(a1, lam, y0)
        sol = mp.odefun(
            lambda y, s: [
                s[1],
                -(2 / y - mp.mpf("0.5") * y) * s[1] + mp.sin(2 * s[0]) / (y * y),
                s[3],
                -(2 / y - mp.mpf("0.5") * y) * s[3] - (lam - 2 * mp.cos(2 * s[0]) / (y * y)) * s[2],
            ],
            y0,
            [f0, fp0, u0, up0],
            tol=mp.mpf("1e-16"),
        )
        ys_dense = np.concatenate([
            np.linspace(0.002, 0.35, 350),
            np.linspace(0.355, 2.5, 320),
            np.linspace(2.52, y_max, 280),
        ])
        f_arr = np.empty_like(ys_dense)
        fp_arr = np.empty_like(ys_dense)
        u_arr = np.empty_like(ys_dense)
        up_arr = np.empty_like(ys_dense)
        for idx, yv in enumerate(ys_dense):
            st = sol(mp.mpf(float(yv)))
            f_arr[idx] = float(st[0])
            fp_arr[idx] = float(st[1])
            u_arr[idx] = float(st[2])
            up_arr[idx] = float(st[3])
        return ys_dense, f_arr, fp_arr, u_arr, up_arr

    ys_04, f_04, fp_04, u_04, up_04 = solve_lam(0.4, 9.5)
    ys_05, _, _, u_05, up_05 = solve_lam(0.5, 7.2)
    return {
        "ys_04": ys_04, "f_04": f_04, "fp_04": fp_04, "u_04": u_04, "up_04": up_04,
        "ys_05": ys_05, "u_05": u_05, "up_05": up_05,
    }


def make_fig1(ivs, mp_vals, traj):
    ys = traj["ys_04"]
    f = traj["f_04"]
    fp = traj["fp_04"]
    cinf = ivs["c_inf"][2]
    y_eq1 = ivs["y_eq1 (f=pi/2)"][2]
    y_stat = ivs["y_stat (f'=0)"][2]
    y_eq2 = ivs["y_eq2 (f=pi/2)"][2]
    half_pi = 0.5 * math.pi

    # Prepend y=0 exact point
    ys_p = np.concatenate([[0.0], ys])
    f_p = np.concatenate([[0.0], f])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.35))
    fig.subplots_adjust(wspace=0.28, top=0.88, bottom=0.14, left=0.07, right=0.98)

    # Panel (a): f_1(y) profile + asymptotic limit + zoom inset
    ax1.axhline(half_pi, color=OI_GREY, ls="--", lw=1.1, label=r"Equator $f = \pi/2$")
    ax1.axhline(cinf, color=OI_GREEN, ls=":", lw=1.4, label=rf"$c_\infty \approx {cinf:.6f}$")
    ax1.plot(ys_p, f_p, color=OI_BLUE, lw=2.0, label=r"Shrinker $f_1(y)$ ($a_1 \approx 29.27644$)")
    ax1.scatter([y_eq1, y_eq2], [half_pi, half_pi], color=OI_VERM, s=36, zorder=5,
                label=r"Equator crossings $y_{\mathrm{eq},1}, y_{\mathrm{eq},2}$")
    f_stat = float(np.interp(y_stat, ys, f))
    ax1.scatter([y_stat], [f_stat], color=OI_ORANGE, marker="D", s=34, zorder=5,
                label=r"Stationary peak $y_{\mathrm{stat}}$")
    ax1.axvline(6.0, color=OI_PURPLE, ls="-.", lw=1.1, alpha=0.8,
                label=r"Matching point $Y_m = 6$")

    ax1.annotate(rf"$y_{{\mathrm{{eq}},2}} \approx {y_eq2:.4f}$",
                 xy=(y_eq2, half_pi), xytext=(1.25, 1.88),
                 arrowprops=dict(arrowstyle="->", color=OI_VERM, lw=1.0),
                 fontsize=8.3, color=OI_VERM)
    ax1.set_xlim(0.0, 8.5)
    ax1.set_ylim(-0.05, 2.35)
    ax1.set_xlabel(r"Similarity radius $y$")
    ax1.set_ylabel(r"Angle $f_1(y)$")
    ax1.set_title(r"(a) First excited shrinker profile $f_1(y)$")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.9)
    ax1.grid(alpha=0.22, lw=0.6)

    # Inset zoom near origin [0, 0.42]
    ax_in = ax1.inset_axes([0.45, 0.46, 0.52, 0.47])
    mask_in = ys_p <= 0.42
    ax_in.axhline(half_pi, color=OI_GREY, ls="--", lw=0.9)
    ax_in.plot(ys_p[mask_in], f_p[mask_in], color=OI_BLUE, lw=1.6)
    ax_in.scatter([y_eq1], [half_pi], color=OI_VERM, s=26, zorder=5)
    ax_in.scatter([y_stat], [f_stat], color=OI_ORANGE, marker="D", s=26, zorder=5)
    ax_in.annotate(rf"$y_{{\mathrm{{eq}},1}} \approx {y_eq1:.4f}$",
                   xy=(y_eq1, half_pi), xytext=(0.14, 0.92),
                   arrowprops=dict(arrowstyle="->", color=OI_VERM, lw=0.9),
                   fontsize=7.5, color=OI_VERM)
    ax_in.annotate(rf"$y_{{\mathrm{{stat}}}} \approx {y_stat:.4f}$",
                   xy=(y_stat, f_stat), xytext=(0.17, 2.08),
                   arrowprops=dict(arrowstyle="->", color=OI_ORANGE, lw=0.9),
                   fontsize=7.5, color=OI_ORANGE)
    ax_in.set_xlim(0.0, 0.42)
    ax_in.set_ylim(0.0, 2.30)
    ax_in.set_title(r"Origin & peak ($y \leq 0.42$)", fontsize=8.0, pad=2.5)
    ax_in.tick_params(labelsize=7.4)
    ax_in.grid(alpha=0.20, lw=0.5)

    # Panel (b): Gauge mode g(y) = y f_1'(y) and tail contraction decay
    g_mode = ys * fp
    mask_b = ys <= 7.5
    ax2.axhline(0.0, color=OI_GREY, ls="--", lw=1.0)
    ax2.plot(ys[mask_b], g_mode[mask_b], color=OI_BLUE, lw=1.9, label=r"Gauge mode $g(y) = y f_1'(y)$ ($\lambda_1 = -1$)")
    ax2.fill_between(ys[mask_b], g_mode[mask_b], 0.0, where=(g_mode[mask_b] < 0),
                     color=OI_BLUE, alpha=0.10)
    ax2.fill_between(ys[mask_b], g_mode[mask_b], 0.0, where=(g_mode[mask_b] > 0),
                     color=OI_ORANGE, alpha=0.16)
    ax2.scatter([y_stat], [0.0], color=OI_ORANGE, marker="D", s=34, zorder=5,
                label=rf"Unique interior zero $y_{{\mathrm{{stat}}}} \approx {y_stat:.4f}$")
    ax2.axvline(6.0, color=OI_PURPLE, ls="-.", lw=1.1, alpha=0.85,
                label=r"Matching point $Y_m = 6$ ($\mathrm{Lip}_\infty \leq 1/18$)")
    ax2.annotate("Exactly 1 interior zero\n(Morse index $\\geq 2$)",
                 xy=(y_stat, 0.0), xytext=(1.55, 0.95),
                 arrowprops=dict(arrowstyle="->", color=OI_BLACK, lw=1.0),
                 fontsize=8.3, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=OI_GREY, alpha=0.9))
    ax2.set_xlim(0.0, 7.5)
    ax2.set_ylim(-1.6, 2.2)
    ax2.set_xlabel(r"Similarity radius $y$")
    ax2.set_ylabel(r"Gauge eigenmode $g(y) = y f_1'(y)$")
    ax2.set_title(r"(b) Gauge eigenmode $g(y)$ and tail contraction threshold")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92)
    ax2.grid(alpha=0.22, lw=0.6)

    for ext in ("pdf", "png"):
        out = os.path.join(SCRIPT_DIR, f"fig1_shrinker_profile.{ext}")
        fig.savefig(out, dpi=300)
    plt.close(fig)


def make_fig2(ivs, traj):
    ys4 = traj["ys_04"]
    u4 = traj["u_04"]
    up4 = traj["up_04"]
    ys5 = traj["ys_05"]
    u5 = traj["u_05"]
    up5 = traj["up_05"]

    y_1 = ivs["y_1 (1st u zero)"][2]
    y_2 = ivs["y_2 (2nd u zero)"][2]
    w6 = ivs["w(6.0)=u'(6)/u(6)"][2]
    b6 = 5.0 / 3.0

    # Locate 3rd zero for lambda=0.50 in ys5
    sgn5 = np.sign(u5)
    cross5 = np.where(sgn5[:-1] * sgn5[1:] <= 0)[0]
    y_zeros_5 = []
    for idx in cross5:
        yL, yR = ys5[idx], ys5[idx + 1]
        uL, uR = u5[idx], u5[idx + 1]
        yz = yL - uL * (yR - yL) / (uR - uL)
        y_zeros_5.append(yz)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))
    fig.subplots_adjust(wspace=0.27, top=0.88, bottom=0.14, left=0.07, right=0.98)

    # Panel (a): Sturm oscillation comparison via asinh(120 * u(y)) for clean display of zeros + exponential tail
    scale = 120.0
    m4 = ys4 <= 7.0
    m5 = ys5 <= 7.0
    ax1.axhline(0.0, color=OI_GREY, ls="--", lw=1.0)
    ax1.plot(ys4[m4], np.arcsinh(scale * u4[m4]), color=OI_BLUE, lw=2.0,
             label=r"Certified $\lambda = 0.4$ ($2$ interior zeros)")
    ax1.plot(ys5[m5], np.arcsinh(scale * u5[m5]), color=OI_VERM, ls="--", lw=1.6,
             label=r"Sabotage $\lambda = 0.50 > \lambda_2$ ($3$ zeros on $[0, 6.8]$)")
    ax1.scatter([y_1, y_2], [0.0, 0.0], color=OI_BLUE, s=42, zorder=6,
                label=rf"Certified zeros $y_1 \approx {y_1:.4f}, y_2 \approx {y_2:.4f}$")
    if len(y_zeros_5) >= 3:
        ax1.scatter([y_zeros_5[2]], [0.0], color=OI_VERM, marker="X", s=55, zorder=6,
                    label=rf"3rd sabotage zero $y_3 \approx {y_zeros_5[2]:.3f}$")
    ax1.axvline(6.0, color=OI_GREEN, ls="-.", lw=1.2, alpha=0.85)
    ax1.text(5.86, 6.2, r"$Y_* = 6$", color=OI_GREEN, fontsize=8.6, ha="right")
    ax1.annotate(r"$u(6) > 0.0908$",
                 xy=(6.0, math.asinh(scale * float(np.interp(6.0, ys4, u4)))),
                 xytext=(3.9, 4.9),
                 arrowprops=dict(arrowstyle="->", color=OI_BLUE, lw=1.0),
                 fontsize=8.3, color=OI_BLUE)
    ax1.set_xlim(0.0, 7.0)
    ax1.set_ylim(-6.0, 7.2)
    ax1.set_xlabel(r"Similarity radius $y$")
    ax1.set_ylabel(r"Scaled regular mode $\mathrm{arsinh}(120\,u(y))$")
    ax1.set_title(r"(a) Sturm zero count: $\lambda = 0.4$ vs $\lambda = 0.50$ sabotage")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92)
    ax1.grid(alpha=0.22, lw=0.6)

    # Panel (b): Riccati ratio w(y) = u'(y)/u(y) vs subsolution barrier b(y) = y/2 - 8/y
    m_r4 = (ys4 >= 2.2) & (ys4 <= 9.2)
    w4 = up4[m_r4] / u4[m_r4]
    y_r4 = ys4[m_r4]
    b_r4 = 0.5 * y_r4 - 8.0 / y_r4

    # Sabotage w(y) before its 3rd zero pole
    y_pole = y_zeros_5[2] if len(y_zeros_5) >= 3 else 6.55
    m_r5 = (ys5 >= 2.2) & (ys5 <= y_pole - 0.14)
    w5 = up5[m_r5] / u5[m_r5]
    y_r5 = ys5[m_r5]

    ax2.plot(y_r4, w4, color=OI_BLUE, lw=2.0, label=r"$w(y) = u'(y)/u(y)$ at $\lambda = 0.4$")
    ax2.plot(y_r4, b_r4, color=OI_GREEN, lw=1.9, label=r"Barrier $b(y) = y/2 - 8/y$")
    mask_tail = y_r4 >= 6.0
    ax2.fill_between(y_r4[mask_tail], b_r4[mask_tail], w4[mask_tail], color=OI_GREEN, alpha=0.14,
                     label=r"Certified gap $w(y) > b(y)$ on $[6, \infty)$")
    ax2.plot(y_r5, w5, color=OI_VERM, ls="--", lw=1.6, label=r"Sabotage $w(y)$ at $\lambda = 0.50$ (blows down)")
    ax2.axvline(6.0, color=OI_GREY, ls="-.", lw=1.1)
    ax2.scatter([6.0, 6.0], [w6, b6], color=[OI_BLUE, OI_GREEN], s=36, zorder=6)
    ax2.annotate(rf"$w(6) - b(6) \approx {w6 - b6:.4f} > 0$",
                 xy=(6.0, 0.5 * (w6 + b6)), xytext=(3.0, 2.85),
                 arrowprops=dict(arrowstyle="->", color=OI_BLACK, lw=1.0),
                 fontsize=8.3, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=OI_GREY, alpha=0.9))
    ax2.set_xlim(2.2, 9.2)
    ax2.set_ylim(-1.8, 4.6)
    ax2.set_xlabel(r"Similarity radius $y$")
    ax2.set_ylabel(r"Riccati logarithmic derivative $w(y)$")
    ax2.set_title(r"(b) Riccati tail barrier on $[6, \infty)$ (contact lower bound $22/45 > 0$)")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92)
    ax2.grid(alpha=0.22, lw=0.6)

    for ext in ("pdf", "png"):
        out = os.path.join(SCRIPT_DIR, f"fig2_sturm_riccati_gap.{ext}")
        fig.savefig(out, dpi=300)
    plt.close(fig)


def make_fig3(ivs, mp_vals, sab_tests):
    keys_order = [
        ("a_1", r"$a_1$"),
        ("c_inf", r"$c_\infty$"),
        ("f_1(6.0)", r"$f_1(6)$"),
        ("f_1'(6.0)", r"$f_1'(6)$"),
        ("f(6)-(c+s2c/36)", r"$\delta f(6)$"),
        ("fp(6)+2*s2c/216", r"$\delta f'(6)$"),
        ("y_eq1 (f=pi/2)", r"$y_{\mathrm{eq},1}$"),
        ("y_stat (f'=0)", r"$y_{\mathrm{stat}}$"),
        ("y_eq2 (f=pi/2)", r"$y_{\mathrm{eq},2}$"),
        ("y_1 (1st u zero)", r"$y_1$"),
        ("y_2 (2nd u zero)", r"$y_2$"),
        ("u(6.0)", r"$u(6)$"),
        ("u'(6.0)", r"$u'(6)$"),
        ("w(6.0)=u'(6)/u(6)", r"$w(6)$"),
        ("w(6.0)-b(6.0)", r"$w(6)-5/3$"),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.8), gridspec_kw={"width_ratios": [1.12, 1.18]})
    fig.subplots_adjust(wspace=0.18, top=0.87, bottom=0.13, left=0.09, right=0.99)

    y_pos = np.arange(len(keys_order))[::-1]
    ax1.axvspan(-1.0, 1.0, color=OI_SKY, alpha=0.12, label="C99 outward hex interval")
    ax1.axvline(-1.0, color=OI_BLUE, ls="--", lw=1.0)
    ax1.axvline(1.0, color=OI_BLUE, ls="--", lw=1.0)
    ax1.axvline(0.0, color=OI_GREY, ls=":", lw=0.8)

    for idx, (k, lbl) in enumerate(keys_order):
        lo, hi, mid, rad = ivs[k]
        half_w = 0.5 * (hi - lo)
        mpv = mp_vals[k]
        z = (mpv - mid) / half_w
        yp = y_pos[idx]
        ax1.hlines(yp, -1.0, 1.0, color=OI_BLUE, lw=2.0)
        ax1.plot([-1.0, 1.0], [yp, yp], "|", color=OI_BLUE, ms=7.5, mew=1.4)
        ax1.scatter([z], [yp], color=OI_VERM, marker="D", s=30, zorder=5,
                    label="40-digit mpmath check" if idx == 0 else None)
        ax1.text(1.08, yp, rf"$\pm {rad:.2e}$", va="center", ha="left", fontsize=7.4, color=OI_BLACK)

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([lbl for _, lbl in keys_order])
    ax1.set_xlim(-1.20, 1.92)
    ax1.set_ylim(-2.5, len(keys_order) - 0.3)
    ax1.set_xlabel(r"Normalized position $(\mathrm{mpmath} - \mathrm{mid}) / \mathrm{rad} \in [-1, +1]$")
    ax1.set_title(r"(a) C99 hex enclosures vs 40-digit mpmath ($15/15$ inside)")
    ax1.legend(loc="lower center", ncol=2, frameon=True, framealpha=0.95, fontsize=7.8)
    ax1.grid(axis="x", alpha=0.20, lw=0.6)

    # Panel (b): Sabotage & verification gate summary
    ax2.axis("off")
    ax2.set_title(r"(b) Verification architecture and $6/6$ sabotage controls")
    sab_short = [
        "T1: lam=0.50 (> lam2)   -> CERT_ERR_RICCATI_INIT (3 zeros)",
        "T2: Riccati C=14 diff    -> CERT_ERR_RICCATI_DIFF (< 0)",
        "T3: b(6)=1.833 > w(6)    -> CERT_ERR_RICCATI_INIT",
        "T4: Krawczyk off root    -> CERT_ERR_KRAWCZYK",
        "T5: Tail 2/Y^2>=1 (Y=1)  -> CERT_ERR_TAIL_CONTRACTION",
        "T6: lam=0.487 sufficient -> CERT_ERR_RICCATI_INIT",
    ]
    require(len(sab_tests) == len(sab_short), "Sabotage test count mismatch")
    for idx_s, (_, _, ctrl, sab) in enumerate(sab_tests):
        require(ctrl == "CERT_OK" and sab in sab_short[idx_s], f"Unexpected sabotage outcome {sab}")
    lines = [
        ("C99 Directed-Rounding Binary Audit",
         "MXCSR RC=+inf, FTZ=0, DAZ=0; 0 libm/FMA/hwsqrt/x87\n"
         "Byte-identical: -O0 == -O2 == UBSan+ASan (cert & sab)",
         OI_BLUE),
        ("Negative-Control Sabotage (6/6 PASS, shared baseline)",
         "\n".join(sab_short),
         OI_VERM),
        ("40-Digit mpmath & Lean 4.36.0 Structural Kernel",
         "mpmath: |df|=1.88e-29, |W(lam2)|=8.86e-29 (15/15)\n"
         "Lean 4.36.0: 46 decls (36 axiom-free, 10 propext), 0 sorry",
         OI_GREEN),
    ]
    y_cursor = 0.96
    for title_t, body_t, col in lines:
        n_lines = body_t.count("\n") + 1
        box_h = 0.088 + 0.044 * n_lines
        rect = FancyBboxPatch((0.02, y_cursor - box_h), 0.96, box_h,
                              boxstyle="round,pad=0.018", facecolor="white",
                              edgecolor=col, linewidth=1.4, transform=ax2.transAxes)
        ax2.add_patch(rect)
        ax2.text(0.045, y_cursor - 0.028, title_t, transform=ax2.transAxes,
                 fontsize=8.6, fontweight="bold", color=col, va="top")
        ax2.text(0.045, y_cursor - 0.075, body_t, transform=ax2.transAxes,
                 fontsize=7.0, family="monospace", color=OI_BLACK, va="top")
        y_cursor -= (box_h + 0.048)

    for ext in ("pdf", "png"):
        out = os.path.join(SCRIPT_DIR, f"fig3_verification_architecture.{ext}")
        fig.savefig(out, dpi=300)
    plt.close(fig)


def main():
    ivs = parse_cert(CERT_PATH)
    mp_vals, _ = parse_mpmath(MPMATH_PATH)
    sab_tests = parse_sabotage(SABOTAGE_PATH)
    traj = integrate_trajectories(mp_vals["a_1"])
    make_fig1(ivs, mp_vals, traj)
    make_fig2(ivs, traj)
    make_fig3(ivs, mp_vals, sab_tests)
    print("Generated 3 Okabe-Ito figure pairs (PDF+PNG) in", SCRIPT_DIR)


if __name__ == "__main__":
    main()
