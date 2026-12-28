#!/usr/bin/env python3
"""
Independent 40-digit mpmath cross-check for PWP #68:
  First Excited Corotational Harmonic-Map Shrinker R^3 -> S^3 (lambda_2 > 0.4).

Verifies high-precision values of a_1, c_inf, f_1(6), f_1'(6), equator crossings
y_eq1, y_eq2, stationary point y_stat, Sturm zeros y_1, y_2 at lambda = 0.4,
u(6), u'(6), w(6), Riccati margin w(6) - 5/3, and checks strict membership of
every 40-digit value inside the exact IEEE-754 hex intervals emitted by the
zero-libm C99 certifier (results/cert_O2.txt).
"""
import os
import re
import sys
import time
import mpmath as mp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PKG_DIR = os.path.dirname(SCRIPT_DIR)
CERT_OUT = os.path.join(PKG_DIR, "results", "cert_O2.txt")

HEX_IV_RE = re.compile(r"^\s+(.*?)\s+=\s+\[.*?\(\[([^\],]+),\s*([^\]]+)\],\s*rad=")


def parse_hex_intervals(path):
    ivs = {}
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            m = HEX_IV_RE.match(line)
            if not m:
                continue
            name, lo_hex, hi_hex = m.group(1), m.group(2), m.group(3)
            lo = mp.mpf(float.fromhex(lo_hex))
            hi = mp.mpf(float.fromhex(hi_hex))
            ivs[name] = (lo, hi)
    return ivs


def origin_taylor(a1, lam, y0, N_odd=25):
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
    if lam is not None:
        for m in range(3, M + 1, 2):
            rhs = (mp.mpf("0.5") * (m - 2) - lam) * u_c[m - 2]
            for k in range(2, m, 2):
                rhs += 2 * C_c[k] * u_c[m - k]
            u_c[m] = rhs / (m * (m + 1) - 2)
    f_v = fp_v = u_v = up_v = mp.mpf(0)
    yp = y0
    y02 = y0 * y0
    for m in range(1, M + 1, 2):
        f_v += f_c[m] * yp
        fp_v += m * f_c[m] * (yp / y0)
        if lam is not None:
            u_v += u_c[m] * yp
            up_v += m * u_c[m] * (yp / y0)
        yp *= y02
    return f_v, fp_v, u_v, up_v


def tail_series(c, lam, Y, K=35):
    z = mp.mpf(1) / (Y * Y)
    g = [mp.mpf(0)] * (K + 1)
    S = [mp.mpf(0)] * (K + 1)
    C = [mp.mpf(0)] * (K + 1)
    w = [mp.mpf(0)] * (K + 1)
    g[0] = c
    S[0] = mp.sin(2 * c)
    C[0] = mp.cos(2 * c)
    w[0] = mp.mpf(1)
    for k in range(1, K + 1):
        g[k] = (S[k - 1] - 2 * (k - 1) * (2 * k - 3) * g[k - 1]) / k
        sk = sum(j * g[j] * C[k - j] for j in range(1, k + 1))
        ck = -sum(j * g[j] * S[k - j] for j in range(1, k + 1))
        S[k] = 2 * sk / k
        C[k] = 2 * ck / k
        if lam is not None:
            rhs_w = -(4 * (k - 1) * (k - 2) + (2 - 8 * lam) * (k - 1) + 2 * lam * (2 * lam + 1)) * w[k - 1]
            for j in range(0, k):
                rhs_w += 2 * C[j] * w[k - 1 - j]
            w[k] = rhs_w / k
    fv = dfdz = H = dHdz = mp.mpf(0)
    zp = mp.mpf(1)
    for k in range(0, K + 1):
        fv += g[k] * zp
        H += w[k] * zp
        if k >= 1:
            dfdz += k * g[k] * (zp / z)
            dHdz += k * w[k] * (zp / z)
        zp *= z
    fpv = -2 * dfdz / (Y ** 3)
    if lam is None:
        return fv, fpv, None, None
    y2l = Y ** (2 * lam)
    return fv, fpv, y2l * H, (y2l / Y) * (2 * lam * H - 2 * z * dHdz)


def main():
    t0 = time.time()
    mp.mp.dps = 40

    a1 = mp.mpf("29.27644268558161750682250325753335")
    cinf = mp.mpf("1.38627705705699383589025274736849")
    lam2 = mp.mpf("0.486252294063604103163110089185")
    lam_t = mp.mpf("0.4")

    y0 = mp.mpf("0.002")
    Y_m = mp.mpf("6.0")
    Y_inf = mp.mpf("18.0")

    # 1. Verify f_1 matching at Y_m = 6.0
    f0, fp0, u0, up0 = origin_taylor(a1, lam_t, y0)
    sol_04 = mp.odefun(
        lambda y, s: [
            s[1],
            -(2 / y - mp.mpf("0.5") * y) * s[1] + mp.sin(2 * s[0]) / (y * y),
            s[3],
            -(2 / y - mp.mpf("0.5") * y) * s[3] - (lam_t - 2 * mp.cos(2 * s[0]) / (y * y)) * s[2],
        ],
        y0,
        [f0, fp0, u0, up0],
        tol=mp.mpf("1e-32"),
    )
    fm, fpm, u6, up6 = sol_04(Y_m)

    fi, fpi, _, _ = tail_series(cinf, None, Y_inf)
    sol_f_bwd = mp.odefun(
        lambda tau, s: [
            -s[1],
            (2 / (Y_inf - tau) - mp.mpf("0.5") * (Y_inf - tau)) * s[1]
            - mp.sin(2 * s[0]) / ((Y_inf - tau) ** 2),
        ],
        mp.mpf(0),
        [fi, fpi],
        tol=mp.mpf("1e-32"),
    )
    fp, fpp = sol_f_bwd(Y_inf - Y_m)
    res_f = abs(fm - fp)
    res_fp = abs(fpm - fpp)
    if res_f > mp.mpf("1e-28") or res_fp > mp.mpf("1e-28"):
        raise RuntimeError(f"Matching residual too large: {res_f}, {res_fp}")

    # 2. Refine crossings by mpmath.findroot
    y_eq1 = mp.findroot(lambda y: sol_04(y)[0] - mp.pi / 2, mp.mpf("0.08930504646"))
    y_stat = mp.findroot(lambda y: sol_04(y)[1], mp.mpf("0.22628094646"))
    y_eq2 = mp.findroot(lambda y: sol_04(y)[0] - mp.pi / 2, mp.mpf("0.9420763310"))
    y_1 = mp.findroot(lambda y: sol_04(y)[2], mp.mpf("0.22475177108"))
    y_2 = mp.findroot(lambda y: sol_04(y)[2], mp.mpf("1.78306427861"))

    w6 = up6 / u6
    b6 = mp.mpf(5) / 3
    w6_m_b6 = w6 - b6
    s2c = mp.sin(2 * cinf)
    tail_f6_err = fm - (cinf + s2c / 36)
    tail_fp6_err = fpm + 2 * s2c / 216

    # 3. Verify lambda_2 Wronskian at Y_m = 6.0
    f0, fp0, u02, up02 = origin_taylor(a1, lam2, y0)
    sol_l2 = mp.odefun(
        lambda y, s: [
            s[1],
            -(2 / y - mp.mpf("0.5") * y) * s[1] + mp.sin(2 * s[0]) / (y * y),
            s[3],
            -(2 / y - mp.mpf("0.5") * y) * s[3] - (lam2 - 2 * mp.cos(2 * s[0]) / (y * y)) * s[2],
        ],
        y0,
        [f0, fp0, u02, up02],
        tol=mp.mpf("1e-32"),
    )
    _, _, um2, upm2 = sol_l2(Y_m)
    fi, fpi, ui2, upi2 = tail_series(cinf, lam2, Y_inf)
    sol_l2_bwd = mp.odefun(
        lambda tau, s: [
            -s[1],
            (2 / (Y_inf - tau) - mp.mpf("0.5") * (Y_inf - tau)) * s[1]
            - mp.sin(2 * s[0]) / ((Y_inf - tau) ** 2),
            -s[3],
            (2 / (Y_inf - tau) - mp.mpf("0.5") * (Y_inf - tau)) * s[3]
            + (lam2 - 2 * mp.cos(2 * s[0]) / ((Y_inf - tau) ** 2)) * s[2],
        ],
        mp.mpf(0),
        [fi, fpi, ui2, upi2],
        tol=mp.mpf("1e-32"),
    )
    _, _, up2, upp2 = sol_l2_bwd(Y_inf - Y_m)
    W2 = um2 * upp2 - upm2 * up2
    if abs(W2) > mp.mpf("1e-26"):
        raise RuntimeError(f"lambda_2 Wronskian too large: {abs(W2)}")

    # 4. Cross-check strict containment inside C99 certified hex intervals
    if not os.path.exists(CERT_OUT):
        raise RuntimeError(f"Missing C99 certificate output: {CERT_OUT}")
    ivs = parse_hex_intervals(CERT_OUT)

    checks = [
        ("a_1", a1),
        ("c_inf", cinf),
        ("f_1(6.0)", fm),
        ("f_1'(6.0)", fpm),
        ("f(6)-(c+s2c/36)", tail_f6_err),
        ("fp(6)+2*s2c/216", tail_fp6_err),
        ("y_eq1 (f=pi/2)", y_eq1),
        ("y_stat (f'=0)", y_stat),
        ("y_eq2 (f=pi/2)", y_eq2),
        ("y_1 (1st u zero)", y_1),
        ("y_2 (2nd u zero)", y_2),
        ("u(6.0)", u6),
        ("u'(6.0)", up6),
        ("w(6.0)=u'(6)/u(6)", w6),
        ("w(6.0)-b(6.0)", w6_m_b6),
    ]

    print("PWP68 40-DIGIT MPMATH CROSS-CHECK")
    print(f"  f_1 matching residual at Y_m=6.0: |df|={mp.nstr(res_f, 4)}, |df'|={mp.nstr(res_fp, 4)}")
    print(f"  lambda_2 Wronskian at Y_m=6.0   : |W|={mp.nstr(abs(W2), 4)} (lambda_2={mp.nstr(lam2, 30)})")
    for key, val in checks:
        if key not in ivs:
            raise RuntimeError(f"Missing key {key!r} in {CERT_OUT}")
        lo, hi = ivs[key]
        inside = (lo < val < hi)
        print(f"  {key:<18} = {mp.nstr(val, 22):<26} in C99_hex_iv: {inside}")
        if not inside:
            raise RuntimeError(f"Value {key}={val} outside C99 interval [{lo}, {hi}]")

    print(f"ALL {len(checks)}/{len(checks)} MPMATH MEMBERSHIP CHECKS PASSED in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
