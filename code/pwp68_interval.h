/* pwp68_interval.h
 *
 * Standalone zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99
 * interval arithmetic header for PWP #68 (First Excited Corotational
 * Harmonic-Map Shrinker R^3 -> S^3, spectral gap lambda_2 > 0.4).
 *
 * All interval arithmetic runs with x86-64 SSE MXCSR rounding mode RC = +inf,
 * FTZ = 0, DAZ = 0. Under RC = +inf, an interval I { n, h } represents [-n, h].
 * Zero <math.h>, zero libm, zero FMA, zero hwsqrt, zero x87 instructions.
 */
#ifndef PWP68_INTERVAL_H
#define PWP68_INTERVAL_H

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

/* ==================== MXCSR Directed Rounding (Zero-libm) ==================== */

static inline uint32_t pwp_get_mxcsr(void) {
    uint32_t m = 0u;
    __asm__ volatile ("stmxcsr %0" : "=m"(m) : : "memory");
    return m;
}

static inline void pwp_set_mxcsr(uint32_t m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m) : "memory");
}

static int g_pwp_bad = 0;

static __attribute__((noinline)) void pwp_check_mxcsr_up(void) {
    uint32_t m = pwp_get_mxcsr();
    /* Require RC == +inf (0x4000), FTZ (0x8000) == 0, DAZ (0x0040) == 0 */
    if (((m & 0x6000u) != 0x4000u) || ((m & 0x8040u) != 0u)) {
        g_pwp_bad = 1;
    }
}

static __attribute__((noinline)) void pwp_set_round_up(void) {
    uint32_t m = pwp_get_mxcsr();
    m = (m & ~(0x6000u | 0x8000u | 0x0040u)) | 0x4000u;
    pwp_set_mxcsr(m);
    pwp_check_mxcsr_up();
}

static __attribute__((noinline)) void pwp_set_round_near(void) {
    uint32_t m = pwp_get_mxcsr();
    m = (m & ~(0x6000u | 0x8000u | 0x0040u));
    pwp_set_mxcsr(m);
}

/* ==================== Directed-Rounding Interval Arithmetic ==================== */
/* Under RC = +inf, I { n, h } represents [-n, h]. */

typedef struct { double n, h; } I;

static inline double pwp_dmax(double a, double b) { return a > b ? a : b; }
static inline double pwp_dmin(double a, double b) { return a < b ? a : b; }
static inline double pwp_dabs(double a) { return a < 0.0 ? -a : a; }

static inline I ipt(double x) {
    I r;
    r.n = -x;
    r.h = x;
    if (!(x <= 1e300 && x >= -1e300)) g_pwp_bad = 1;
    return r;
}

static inline I iiv(double a, double b) {
    I r;
    r.n = -a;
    r.h = b;
    if (!(a <= b && a >= -1e300 && b <= 1e300)) g_pwp_bad = 1;
    return r;
}

static inline double ilo(I a) { return -a.n; }
static inline double ihi(I a) { return a.h; }
static inline double imag(I a) { return pwp_dmax(pwp_dabs(a.n), pwp_dabs(a.h)); }
static inline double iwid(I a) { return a.h + a.n; }

static __attribute__((noinline)) double imid(I a) {
    double m;
    pwp_set_round_near();
    m = 0.5 * (a.h - a.n);
    pwp_set_round_up();
    return m;
}

static inline I iadd(I a, I b) {
    I r;
    r.n = a.n + b.n;
    r.h = a.h + b.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_pwp_bad = 1;
    return r;
}

static inline I ineg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static inline I isub(I a, I b) { return iadd(a, ineg(b)); }

static inline I imul(I a, I b) {
    I r;
    double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = pwp_dmax(pwp_dmax(an * bn, ah * bh), pwp_dmax((-an) * bh, ah * (-bn)));
    r.n = pwp_dmax(pwp_dmax(an * (-bn), (-ah) * bh), pwp_dmax(an * bh, ah * bn));
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_pwp_bad = 1;
    return r;
}

static inline I isq(I a) {
    I r;
    double l = -a.n, h = a.h;
    double m = pwp_dmax(pwp_dabs(l), pwp_dabs(h));
    double s = pwp_dmin(pwp_dabs(l), pwp_dabs(h));
    r.h = m * m;
    r.n = (l <= 0.0 && h >= 0.0) ? 0.0 : ((-s) * s);
    if (!(r.h <= 1e300)) g_pwp_bad = 1;
    return r;
}

static inline I iinv(I a) {
    I r;
    if (!(-a.n > 0.0 || a.h < 0.0)) {
        g_pwp_bad = 1;
        r.n = r.h = 1e300;
        return r;
    }
    r.h = 1.0 / (-a.n);
    r.n = (-1.0) / a.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_pwp_bad = 1;
    return r;
}

static inline I idiv(I a, I b) { return imul(a, iinv(b)); }
static inline I irat(int64_t p, int64_t q) { return idiv(ipt((double)p), ipt((double)q)); }
static inline I iscale(I a, double c) { return imul(a, ipt(c)); }
static inline I ihull(I a, I b) { I r; r.n = pwp_dmax(a.n, b.n); r.h = pwp_dmax(a.h, b.h); return r; }
static inline I isym(double r) { return iiv(-r, r); }
static inline int ipos(I a) { return (-a.n) > 0.0; }
static inline int ineg_s(I a) { return a.h < 0.0; }
static inline int icontained_strict(I inner, I outer) {
    return (ilo(outer) < ilo(inner)) && (ihi(inner) < ihi(outer));
}

static inline I iabs_iv(I a) {
    double l = -a.n, h = a.h;
    if (l >= 0.0) return a;
    if (h <= 0.0) return ineg(a);
    return iiv(0.0, pwp_dmax(-l, h));
}

/* ==================== Exact Outward-Rounded Constants ==================== */

static inline I pwp_pi(void) {
    return iiv(0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1);
}

static inline I pwp_half_pi(void) {
    return iiv(0x1.921fb54442d18p+0, 0x1.921fb54442d19p+0);
}

static inline I pwp_ln2(void) {
    return iiv(0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1);
}

/* ==================== Software sqrt (Zero hwsqrt, Zero libm) ==================== */

static __attribute__((noinline)) double pwp_nsqrt_guess(double x) {
    double y;
    int k;
    pwp_set_round_near();
    if (!(x > 0.0)) { pwp_set_round_up(); return 0.0; }
    y = x > 1.0 ? x : 1.0;
    for (k = 0; k < 80; k++) {
        double z = 0.5 * (y + x / y);
        if (pwp_dabs(z - y) <= 1e-15 * z) { y = z; break; }
        y = z;
    }
    pwp_set_round_up();
    return y;
}

static I isqrt(I a) {
    I r;
    double xlo = -a.n, xhi = a.h, y, e;
    if (!(xlo >= 0.0 && xhi < 1e300)) { g_pwp_bad = 1; return ipt(0.0); }
    if (xhi == 0.0) return ipt(0.0);
    y = pwp_nsqrt_guess(xhi);
    if (y <= 0.0) y = 1e-150;
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        double s = -((-y) * y);
        if (s >= xhi) break;
        y = y + e;
        e = e * 2.0;
    }
    r.h = y;
    if (xlo == 0.0) { r.n = 0.0; return r; }
    y = pwp_nsqrt_guess(xlo);
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        if (y <= 0.0) { y = 0.0; break; }
        if (y * y <= xlo) break;
        y = -((-y) + e);
        e = e * 2.0;
    }
    r.n = -y;
    return r;
}

/* ==================== Rigorous sin(I), cos(I) ==================== */

static __attribute__((noinline)) int pwp_round_near_int(double x) {
    int k;
    pwp_set_round_near();
    if (x >= 0.0) k = (int)(x + 0.5);
    else k = -(int)(-x + 0.5);
    pwp_set_round_up();
    return k;
}

static void isincos_red(I r, I *s_out, I *c_out) {
    /* Valid for any |r| <= 1.0: Taylor to degree 16/17 with exact Lagrange remainder */
    I r2 = isq(r);
    I sp = r, cp = ipt(1.0);
    I ssum = r, csum = ipt(1.0);
    int k;
    for (k = 1; k <= 8; k++) {
        cp = idiv(ineg(imul(cp, r2)), ipt((double)(2 * k - 1) * (double)(2 * k)));
        csum = iadd(csum, cp);
        sp = idiv(ineg(imul(sp, r2)), ipt((double)(2 * k) * (double)(2 * k + 1)));
        ssum = iadd(ssum, sp);
    }
    double rm = imag(r);
    double crem = imag(cp) * (rm * rm) / (17.0 * 18.0);
    double srem = imag(sp) * (rm * rm) / (18.0 * 19.0);
    csum = iadd(csum, isym(crem));
    ssum = iadd(ssum, isym(srem));
    *c_out = iiv(pwp_dmax(-1.0, ilo(csum)), pwp_dmin(1.0, ihi(csum)));
    *s_out = iiv(pwp_dmax(-1.0, ilo(ssum)), pwp_dmin(1.0, ihi(ssum)));
}

static void isincos(I a, I *s_out, I *c_out) {
    double m;
    int q, mod4;
    I half_pi, r, sr, cr;
    if (iwid(a) > 1.0) {
        *s_out = iiv(-1.0, 1.0);
        *c_out = iiv(-1.0, 1.0);
        return;
    }
    m = imid(a);
    if (m > 1e8 || m < -1e8) {
        *s_out = iiv(-1.0, 1.0);
        *c_out = iiv(-1.0, 1.0);
        return;
    }
    q = pwp_round_near_int(m * 0.636619772367581343); /* m / (pi/2) */
    half_pi = pwp_half_pi();
    r = isub(a, iscale(half_pi, (double)q));
    if (imag(r) > 1.0) {
        *s_out = iiv(-1.0, 1.0);
        *c_out = iiv(-1.0, 1.0);
        return;
    }
    isincos_red(r, &sr, &cr);
    mod4 = ((q % 4) + 4) % 4;
    if (mod4 == 0)      { *s_out = sr;        *c_out = cr; }
    else if (mod4 == 1) { *s_out = cr;        *c_out = ineg(sr); }
    else if (mod4 == 2) { *s_out = ineg(sr);  *c_out = ineg(cr); }
    else                { *s_out = ineg(cr);  *c_out = sr; }
}

static inline I icos(I a) { I s, c; isincos(a, &s, &c); return c; }
static inline I isin(I a) { I s, c; isincos(a, &s, &c); return s; }

static I ipow_int(I a, int k) {
    I res = ipt(1.0);
    I base = a;
    int e = k;
    if (e < 0) { base = iinv(a); e = -e; }
    while (e > 0) {
        if (e & 1) res = imul(res, base);
        e >>= 1;
        if (e > 0) base = isq(base);
    }
    return res;
}

/* ==================== Exact Outward Binary64-to-Decimal ==================== */

static void pwp_big_mul_u32(uint32_t *d, int *n, uint32_t mul) {
    uint64_t carry = 0u;
    int i;
    for (i = 0; i < *n; i++) {
        uint64_t v = (uint64_t)d[i] * (uint64_t)mul + carry;
        d[i] = (uint32_t)(v % 1000000000ULL);
        carry = v / 1000000000ULL;
    }
    while (carry > 0u) {
        d[(*n)++] = (uint32_t)(carry % 1000000000ULL);
        carry /= 1000000000ULL;
    }
}

static void pwp_format_outward_dec(double x, int want_ceil, char *buf, size_t cap) {
    uint64_t bits = 0u, exp_bits, mant;
    uint32_t d[140];
    char digs[1300];
    char sig_digs[20];
    int neg, e, nlimbs, shift10, ndigs, dec_exp, mag_ceil, has_rem, len, i, pos;
    const int SIG = 17;

    if (cap < 32u) return;
    if (x == 0.0) {
        snprintf(buf, cap, "0");
        return;
    }
    memcpy(&bits, &x, sizeof(bits));
    neg = (int)(bits >> 63);
    exp_bits = (bits >> 52) & 0x7ffu;
    mant = bits & ((1ULL << 52) - 1ULL);
    if (exp_bits == 0x7ffu) {
        g_pwp_bad = 1;
        snprintf(buf, cap, "INVALID");
        return;
    }
    if (exp_bits == 0u) {
        e = 1 - 1023 - 52;
    } else {
        mant |= (1ULL << 52);
        e = (int)exp_bits - 1023 - 52;
    }

    mag_ceil = neg ? !want_ceil : want_ceil;

    d[0] = (uint32_t)(mant % 1000000000ULL);
    d[1] = (uint32_t)(mant / 1000000000ULL);
    nlimbs = (d[1] > 0u) ? 2 : 1;

    if (e >= 0) {
        int rem = e;
        while (rem >= 30) { pwp_big_mul_u32(d, &nlimbs, 1073741824u); rem -= 30; }
        if (rem > 0) pwp_big_mul_u32(d, &nlimbs, 1u << rem);
        shift10 = 0;
    } else {
        int rem = -e;
        while (rem >= 13) { pwp_big_mul_u32(d, &nlimbs, 1220703125u); rem -= 13; }
        while (rem > 0) { pwp_big_mul_u32(d, &nlimbs, 5u); rem--; }
        shift10 = e;
    }

    ndigs = 0;
    {
        char top[16];
        int k = snprintf(top, sizeof(top), "%u", d[nlimbs - 1]);
        for (i = 0; i < k; i++) digs[ndigs++] = top[i];
        for (i = nlimbs - 2; i >= 0; i--) {
            uint32_t v = d[i];
            int j;
            for (j = 8; j >= 0; j--) {
                digs[ndigs + j] = (char)('0' + (v % 10u));
                v /= 10u;
            }
            ndigs += 9;
        }
    }
    digs[ndigs] = '\0';
    dec_exp = ndigs - 1 + shift10;

    for (i = 0; i < SIG; i++) {
        sig_digs[i] = (i < ndigs) ? digs[i] : '0';
    }
    sig_digs[SIG] = '\0';

    has_rem = 0;
    for (i = SIG; i < ndigs; i++) {
        if (digs[i] != '0') { has_rem = 1; break; }
    }

    if (mag_ceil && has_rem) {
        int carry = 1;
        for (i = SIG - 1; i >= 0; i--) {
            int val = (sig_digs[i] - '0') + carry;
            if (val >= 10) {
                sig_digs[i] = (char)('0' + (val - 10));
                carry = 1;
            } else {
                sig_digs[i] = (char)('0' + val);
                carry = 0;
                break;
            }
        }
        if (carry) {
            sig_digs[0] = '1';
            for (i = 1; i < SIG; i++) sig_digs[i] = '0';
            dec_exp++;
        }
    }

    len = SIG;
    while (len > 1 && sig_digs[len - 1] == '0') len--;
    sig_digs[len] = '\0';

    pos = 0;
    if (neg && pos + 1 < (int)cap) buf[pos++] = '-';

    if (dec_exp >= -4 && dec_exp < SIG) {
        if (dec_exp < 0) {
            pos += snprintf(buf + pos, cap - (size_t)pos, "0.");
            for (i = 0; i < -dec_exp - 1 && pos + 1 < (int)cap; i++) buf[pos++] = '0';
            snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs);
        } else {
            for (i = 0; i <= dec_exp && pos + 1 < (int)cap; i++) {
                buf[pos++] = (i < len) ? sig_digs[i] : '0';
            }
            if (len > dec_exp + 1) {
                buf[pos++] = '.';
                snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs + dec_exp + 1);
            } else {
                buf[pos] = '\0';
            }
        }
    } else {
        buf[pos++] = sig_digs[0];
        if (len > 1) {
            buf[pos++] = '.';
            pos += snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs + 1);
        }
        snprintf(buf + pos, cap - (size_t)pos, "e%+03d", dec_exp);
    }
}

#endif /* PWP68_INTERVAL_H */
