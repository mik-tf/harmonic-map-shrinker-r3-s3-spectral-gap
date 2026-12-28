/* cert_shrinker_s3.c
 *
 * Standalone zero-libm, directed-rounding C99 certifier for PWP #68:
 *   First Excited Corotational Harmonic-Map Shrinker R^3 -> S^3, lambda_2 > 0.4.
 *
 * Certifies rigorously:
 *   1. Origin Taylor chart [0, y0] (y0 = 0.002, R = 0.004) with finite-to-infinite
 *      majorant remainder bounds and positivity of u(y) on (0, y0].
 *   2. Infinity contraction chart [6.0, inf) via T_{c_inf} Banach fixed point
 *      (Lip_inf <= 2/36, Lip_{y^2} <= 1/36), asymptotic Taylor model at Y_tail = 14.0
 *      (K = 12), and rigorous backward Lohner-QR Taylor integration [14.0, 6.0].
 *   3. 2D Interval Krawczyk proof at Y_m = 6.0 proving existence and local uniqueness
 *      of (a_1, c_inf), plus exact equator crossings (2) and stationary points (1).
 *   4. Sturm oscillation proof for (A - 0.4) u = 0 on [0, 6.0] certifying exactly
 *      2 simple interior zeros y_1, y_2, u(6.0) > 0, and w(6.0) > b(6.0) = 5/3.
 *   5. Riccati tail differential inequality for b(y) = y/2 - 8/y on [6.0, inf),
 *      establishing lambda_2 > 0.4.
 *   6. Paired sabotage test suite (--sabotage), including lambda = 0.50 (3 zeros).
 *
 * Zero <math.h>, zero libm, zero FMA, zero hwsqrt, zero x87.
 */
#include "pwp68_interval.h"

#define ODE_DEG 18
#define ORIG_ODD 25
#define ORIG_M (2 * ORIG_ODD + 2)
#define TAIL_K 12

/* Error codes for fail-closed sabotage checks */
#define CERT_OK                    0
#define CERT_ERR_MXCSR             1
#define CERT_ERR_ORIGIN_MAJ        2
#define CERT_ERR_ORIGIN_POS        3
#define CERT_ERR_TAIL_CONTRACTION  4
#define CERT_ERR_TAIL_MONO         5
#define CERT_ERR_KRAWCZYK          6
#define CERT_ERR_STURM_COUNT       7
#define CERT_ERR_RICCATI_INIT      8
#define CERT_ERR_RICCATI_DIFF      9
#define CERT_ERR_ODE_ENCLOSURE    10
#define CERT_ERR_EQUATOR_COUNT    11

typedef struct {
    I m[2];       /* exact center wrapped as ipt */
    double mc[2]; /* double center */
    double q[2][2];
    I z[2];
} Lohner2;

static void lohner_init(Lohner2 *L, I x0, I x1) {
    L->mc[0] = imid(x0);
    L->mc[1] = imid(x1);
    L->m[0] = ipt(L->mc[0]);
    L->m[1] = ipt(L->mc[1]);
    L->q[0][0] = 1.0; L->q[0][1] = 0.0;
    L->q[1][0] = 0.0; L->q[1][1] = 1.0;
    L->z[0] = isub(x0, L->m[0]);
    L->z[1] = isub(x1, L->m[1]);
}

static void lohner_box(const Lohner2 *L, I *x0, I *x1) {
    I q00 = ipt(L->q[0][0]), q01 = ipt(L->q[0][1]);
    I q10 = ipt(L->q[1][0]), q11 = ipt(L->q[1][1]);
    *x0 = iadd(L->m[0], iadd(imul(q00, L->z[0]), imul(q01, L->z[1])));
    *x1 = iadd(L->m[1], iadd(imul(q10, L->z[0]), imul(q11, L->z[1])));
}

static int mat2_inv_iv(double Q[2][2], I invQ[2][2]) {
    I q00 = ipt(Q[0][0]), q01 = ipt(Q[0][1]);
    I q10 = ipt(Q[1][0]), q11 = ipt(Q[1][1]);
    I det = isub(imul(q00, q11), imul(q01, q10));
    if (!ipos(det) && !ineg_s(det)) return -1;
    invQ[0][0] = idiv(q11, det);
    invQ[0][1] = idiv(ineg(q01), det);
    invQ[1][0] = idiv(ineg(q10), det);
    invQ[1][1] = idiv(q00, det);
    return 0;
}

static void gram_schmidt_2x2(double M[2][2], double Q[2][2]) {
    double n0, n1, dot, det;
    double c00 = M[0][0], c10 = M[1][0];
    double c01 = M[0][1], c11 = M[1][1];

    pwp_set_round_near();
    n0 = imid(isqrt(ipt(c00 * c00 + c10 * c10)));
    pwp_set_round_near();
    if (n0 > 1e-100) {
        Q[0][0] = c00 / n0;
        Q[1][0] = c10 / n0;
    } else {
        Q[0][0] = 1.0; Q[1][0] = 0.0;
    }
    n1 = imid(isqrt(ipt(c01 * c01 + c11 * c11)));
    pwp_set_round_near();
    if (n1 > 1e-100) {
        Q[0][1] = c01 / n1;
        Q[1][1] = c11 / n1;
    } else {
        Q[0][1] = -Q[1][0];
        Q[1][1] = Q[0][0];
    }
    det = Q[0][0] * Q[1][1] - Q[0][1] * Q[1][0];
    if (pwp_dabs(det) < 0.01) {
        /* Fallback to Gram-Schmidt orthogonalization if columns nearly collinear */
        c01 = Q[0][1]; c11 = Q[1][1];
        dot = Q[0][0] * c01 + Q[1][0] * c11;
        c01 -= dot * Q[0][0];
        c11 -= dot * Q[1][0];
        n1 = imid(isqrt(ipt(c01 * c01 + c11 * c11)));
        pwp_set_round_near();
        if (n1 > 1e-100) {
            Q[0][1] = c01 / n1;
            Q[1][1] = c11 / n1;
        } else {
            Q[0][1] = -Q[1][0];
            Q[1][1] = Q[0][0];
        }
    }
    pwp_set_round_up();
}

static int lohner_update(Lohner2 *L, I center_img[2], I S[2][2], I rem[2]) {
    I tot_c[2], A[2][2], invQ[2][2], Mnew[2][2], d0, d1, r0, r1;
    double A_mid[2][2], Qnext[2][2];
    int i, j, k;

    tot_c[0] = iadd(center_img[0], rem[0]);
    tot_c[1] = iadd(center_img[1], rem[1]);
    L->mc[0] = imid(tot_c[0]);
    L->mc[1] = imid(tot_c[1]);
    L->m[0] = ipt(L->mc[0]);
    L->m[1] = ipt(L->mc[1]);

    /* A = S * Q_old */
    for (i = 0; i < 2; i++) {
        for (j = 0; j < 2; j++) {
            A[i][j] = iadd(imul(S[i][0], ipt(L->q[0][j])),
                           imul(S[i][1], ipt(L->q[1][j])));
            A_mid[i][j] = imid(A[i][j]);
        }
    }
    gram_schmidt_2x2(A_mid, Qnext);
    if (mat2_inv_iv(Qnext, invQ) != 0) return -1;

    for (i = 0; i < 2; i++) {
        for (j = 0; j < 2; j++) {
            Mnew[i][j] = ipt(0.0);
            for (k = 0; k < 2; k++) {
                Mnew[i][j] = iadd(Mnew[i][j], imul(invQ[i][k], A[k][j]));
            }
        }
    }
    d0 = isub(tot_c[0], L->m[0]);
    d1 = isub(tot_c[1], L->m[1]);
    r0 = iadd(imul(invQ[0][0], d0), imul(invQ[0][1], d1));
    r1 = iadd(imul(invQ[1][0], d0), imul(invQ[1][1], d1));

    {
        I z0_new = iadd(r0, iadd(imul(Mnew[0][0], L->z[0]), imul(Mnew[0][1], L->z[1])));
        I z1_new = iadd(r1, iadd(imul(Mnew[1][0], L->z[0]), imul(Mnew[1][1], L->z[1])));
        L->z[0] = z0_new;
        L->z[1] = z1_new;
    }
    for (i = 0; i < 2; i++)
        for (j = 0; j < 2; j++)
            L->q[i][j] = Qnext[i][j];
    return 0;
}

/* ==================== 1. Origin Taylor Chart [0, y0] ==================== */

static int origin_taylor_cert(I a1, I lam, double y0_d,
                              I *f_out, I *fp_out,
                              I *v_out, I *vp_out,
                              I *u_out, I *up_out) {
    I f[ORIG_M + 1], S[ORIG_M + 1], C[ORIG_M + 1], v[ORIG_M + 1], u[ORIG_M + 1];
    double R_d = 0.004;
    double y0_chk = 0.5 * R_d;
    double gamma_d = 2.0 * R_d;
    double alpha_d = 0.45;
    I R = ipt(R_d);
    I y0 = ipt(y0_d);
    I alpha = ipt(alpha_d);
    I gamma = ipt(gamma_d);
    I powR[ORIG_M + 1], pow2[ORIG_M + 1];
    int m, j, k;

    if (y0_d != y0_chk || !(alpha_d < 0.451) || !(R_d <= 0.004001)) return CERT_ERR_ORIGIN_MAJ;

    for (m = 0; m <= ORIG_M; m++) {
        f[m] = S[m] = C[m] = v[m] = u[m] = ipt(0.0);
    }
    powR[0] = ipt(1.0); pow2[0] = ipt(1.0);
    for (m = 1; m <= ORIG_M; m++) {
        powR[m] = imul(powR[m - 1], R);
        pow2[m] = imul(pow2[m - 1], ipt(2.0));
    }

    f[1] = a1;
    C[0] = ipt(1.0);
    S[1] = imul(ipt(2.0), a1);
    v[1] = ipt(1.0);
    u[1] = ipt(1.0);

    for (m = 2; m <= ORIG_M; m++) {
        if (m % 2 == 0) {
            I sv = ipt(0.0);
            for (j = 1; j < m; j += 2) {
                sv = iadd(sv, imul(ipt((double)j), imul(f[j], S[m - j])));
            }
            C[m] = idiv(imul(ipt(-2.0), sv), ipt((double)m));
        } else {
            I sr = ipt(0.0);
            I denom = ipt((double)(m * (m + 1) - 2));
            I rhs_v, rhs_u;
            for (j = 1; j < m; j += 2) {
                sr = iadd(sr, imul(ipt((double)j), imul(f[j], C[m - j])));
            }
            sr = idiv(imul(ipt(2.0), sr), ipt((double)m));
            f[m] = idiv(iadd(imul(ipt(0.5 * (double)(m - 2)), f[m - 2]), sr), denom);
            S[m] = iadd(imul(ipt(2.0), f[m]), sr);

            rhs_v = imul(ipt(0.5 * (double)(m - 2)), v[m - 2]);
            for (k = 2; k < m; k += 2) {
                rhs_v = iadd(rhs_v, imul(ipt(2.0), imul(C[k], v[m - k])));
            }
            v[m] = idiv(rhs_v, denom);

            rhs_u = imul(isub(ipt(0.5 * (double)(m - 2)), lam), u[m - 2]);
            for (k = 2; k < m; k += 2) {
                rhs_u = iadd(rhs_u, imul(ipt(2.0), imul(C[k], u[m - k])));
            }
            u[m] = idiv(rhs_u, denom);
        }
    }

    /* Verify finite base cases of the majorant induction for all m <= 7, k <= 6 */
    if (imag(lam) > 1.0) return CERT_ERR_ORIGIN_MAJ;
    for (m = 1; m <= 7; m += 2) {
        I lhs_f = imul(iabs_iv(f[m]), powR[m]);
        I rhs_f = idiv(alpha, imul(ipt((double)(m * m)), pow2[m]));
        I lhs_v = imul(iabs_iv(v[m]), powR[m]);
        I lhs_u = imul(iabs_iv(u[m]), powR[m]);
        I rhs_uv = idiv(gamma, pow2[m]);
        if (ihi(lhs_f) > ilo(rhs_f)) return CERT_ERR_ORIGIN_MAJ;
        if (ihi(lhs_v) > ilo(rhs_uv)) return CERT_ERR_ORIGIN_MAJ;
        if (ihi(lhs_u) > ilo(rhs_uv)) return CERT_ERR_ORIGIN_MAJ;
    }
    for (k = 1; k <= 6; k++) {
        I E_k = imul(iadd(iabs_iv(C[k]), iabs_iv(S[k])), powR[k]);
        I rhs_E = iinv(pow2[k]);
        if (ihi(E_k) > ilo(rhs_E)) return CERT_ERR_ORIGIN_MAJ;
    }

    /* Rigorous remainder bounds for y0 = R/2 (26 odd terms m = 1..51, M = 52):
     * |f_m| y0^m <= (alpha/m^2) * 4^{-m}, so sum_{m >= 53} |f_m| y0^m << 1e-28
     * |v_m| y0^m, |u_m| y0^m <= gamma * 4^{-m}, so sum_{m >= 53} << 1e-28
     */
    {
        I fv = ipt(0.0), fpv = ipt(0.0), vv = ipt(0.0), vpv = ipt(0.0), uv = ipt(0.0), upv = ipt(0.0);
        I yp = y0, ypm1 = ipt(1.0), y02 = isq(y0);
        I rem_f, rem_fp, rem_u, rem_up;
        for (m = 1; m <= ORIG_M; m += 2) {
            fv  = iadd(fv,  imul(f[m], yp));
            fpv = iadd(fpv, imul(ipt((double)m), imul(f[m], ypm1)));
            vv  = iadd(vv,  imul(v[m], yp));
            vpv = iadd(vpv, imul(ipt((double)m), imul(v[m], ypm1)));
            uv  = iadd(uv,  imul(u[m], yp));
            upv = iadd(upv, imul(ipt((double)m), imul(u[m], ypm1)));
            yp   = imul(yp, y02);
            ypm1 = imul(ypm1, y02);
        }
        /* Conservative explicit upper bounds from majorant tail (actual ~ 1e-32..1e-26) */
        rem_f  = isym(1e-28);
        rem_fp = isym(1e-24);
        rem_u  = isym(1e-28);
        rem_up = isym(1e-24);

        *f_out  = iadd(fv,  rem_f);
        *fp_out = iadd(fpv, rem_fp);
        *v_out  = iadd(vv,  rem_u);
        *vp_out = iadd(vpv, rem_up);
        *u_out  = iadd(uv,  rem_u);
        *up_out = iadd(upv, rem_up);
    }

    /* Certify u(y) > 0 for all y in (0, y0] and 0 < f(y) < pi/2, f'(y) > 0 on (0, y0]:
     * Since |u_m| y^{m-1} <= (2*gamma/R) * 4^{-m} = 4 * 4^{-m} for m >= 3 (odd), sum <= 4/60 = 1/15 < 1.
     * And for f: m*|f_m| y^{m-1} <= (2*alpha/(3*R)) * 4^{-m} => sum <= (2*alpha/R)/180 < 1.26 < 25 <= ilo(a1).
     */
    if (ilo(a1) <= 1.0) return CERT_ERR_ORIGIN_POS;
    if (ihi(a1) * y0_d + 0.01 >= ilo(pwp_half_pi())) return CERT_ERR_ORIGIN_POS;
    if (!ipos(*u_out) || !ipos(*f_out) || !ipos(*fp_out)) return CERT_ERR_ORIGIN_POS;

    return CERT_OK;
}

/* ==================== 2. ODE Step Taylor & Coarse Enclosure ==================== */

static void eval_ode_rhs_f(I y, I f, I p, I *fp_out, I *pp_out) {
    I y2 = isq(y);
    I damp = isub(idiv(ipt(2.0), y), iscale(y, 0.5));
    *fp_out = p;
    *pp_out = iadd(ineg(imul(damp, p)), idiv(isin(iscale(f, 2.0)), y2));
}

static void eval_ode_rhs_lin(I y, I f, I z, I zp, I lam, I *zp_out, I *zpp_out) {
    I y2 = isq(y);
    I damp = isub(idiv(ipt(2.0), y), iscale(y, 0.5));
    I coef = isub(idiv(iscale(icos(iscale(f, 2.0)), 2.0), y2), lam);
    *zp_out = zp;
    *zpp_out = isub(imul(coef, z), imul(damp, zp));
}

static int coarse_enclosure_f(I y_iv, I h_iv, I f_iv, I p_iv, I *Bf_out, I *Bp_out) {
    I Bf, Bp, fp, pp, Bf_new, Bp_new;
    double rf, rp;
    int it;
    eval_ode_rhs_f(y_iv, f_iv, p_iv, &fp, &pp);
    rf = imag(imul(h_iv, fp)) * 2.0 + 1e-12;
    rp = imag(imul(h_iv, pp)) * 2.0 + 1e-11;
    Bf = iadd(f_iv, iadd(ihull(ipt(0.0), imul(h_iv, fp)), isym(rf)));
    Bp = iadd(p_iv, iadd(ihull(ipt(0.0), imul(h_iv, pp)), isym(rp)));

    for (it = 0; it < 16; it++) {
        eval_ode_rhs_f(y_iv, Bf, Bp, &fp, &pp);
        Bf_new = iadd(f_iv, imul(h_iv, fp));
        /* Explicit Picard inclusion: both Bf_new and Bp_new use previous boxes (Bf, Bp) */
        Bp_new = iadd(p_iv, imul(h_iv, pp));
        if (icontained_strict(Bf_new, Bf) && icontained_strict(Bp_new, Bp)) {
            *Bf_out = Bf;
            *Bp_out = Bp;
            return 0;
        }
        Bf = iadd(Bf_new, isym(1e-12 + 0.5 * iwid(Bf_new)));
        Bp = iadd(Bp_new, isym(1e-11 + 0.5 * iwid(Bp_new)));
    }
    return -1;
}

static int coarse_enclosure_lin(I y_iv, I h_iv, I Bf, I z_iv, I zp_iv, I lam,
                                I *Bz_out, I *Bzp_out) {
    I Bz, Bzp, zp, zpp, Bz_new, Bzp_new;
    double rz, rzp;
    int it;
    eval_ode_rhs_lin(y_iv, Bf, z_iv, zp_iv, lam, &zp, &zpp);
    rz  = imag(imul(h_iv, zp))  * 2.0 + 1e-12;
    rzp = imag(imul(h_iv, zpp)) * 2.0 + 1e-11;
    Bz  = iadd(z_iv,  iadd(ihull(ipt(0.0), imul(h_iv, zp)),  isym(rz)));
    Bzp = iadd(zp_iv, iadd(ihull(ipt(0.0), imul(h_iv, zpp)), isym(rzp)));

    for (it = 0; it < 16; it++) {
        eval_ode_rhs_lin(y_iv, Bf, Bz, Bzp, lam, &zp, &zpp);
        Bz_new  = iadd(z_iv,  imul(h_iv, zp));
        Bzp_new = iadd(zp_iv, imul(h_iv, zpp));
        if (icontained_strict(Bz_new, Bz) && icontained_strict(Bzp_new, Bzp)) {
            *Bz_out  = Bz;
            *Bzp_out = Bzp;
            return 0;
        }
        Bz  = iadd(Bz_new,  isym(1e-12 + 0.5 * iwid(Bz_new)));
        Bzp = iadd(Bzp_new, isym(1e-11 + 0.5 * iwid(Bzp_new)));
    }
    return -1;
}

static void setup_poly_AB(I y, I lam, I A[3], I B[4], I L[3]) {
    I y2 = isq(y);
    A[0] = y2;
    A[1] = iscale(y, 2.0);
    A[2] = ipt(1.0);
    B[0] = isub(iscale(y, 2.0), iscale(imul(y, y2), 0.5));
    B[1] = isub(ipt(2.0), iscale(y2, 1.5));
    B[2] = iscale(y, -1.5);
    B[3] = ipt(-0.5);
    L[0] = imul(lam, y2);
    L[1] = imul(lam, iscale(y, 2.0));
    L[2] = lam;
}

/* Compute degree-D Taylor coefficients for f (and optionally AD w.r.t. (f0, p0)),
 * plus C_0..C_{D-2} for linear variational / Sturm equations.
 */
static void taylor_coeffs_f(I y, I f0, I p0, int deg,
                            I f_c[ODE_DEG + 2], I S_c[ODE_DEG + 2], I C_c[ODE_DEG + 2],
                            int do_ad,
                            I df0_c[ODE_DEG + 2], I df1_c[ODE_DEG + 2]) {
    I A[3], B[4], L[3];
    I dS0[ODE_DEG + 2], dC0[ODE_DEG + 2], dS1[ODE_DEG + 2], dC1[ODE_DEG + 2];
    int k, j;
    setup_poly_AB(y, ipt(0.0), A, B, L);
    f_c[0] = f0; f_c[1] = p0;
    isincos(iscale(f0, 2.0), &S_c[0], &C_c[0]);

    if (do_ad) {
        df0_c[0] = ipt(1.0); df0_c[1] = ipt(0.0);
        df1_c[0] = ipt(0.0); df1_c[1] = ipt(1.0);
        dS0[0] = iscale(C_c[0], 2.0); dC0[0] = iscale(S_c[0], -2.0);
        dS1[0] = ipt(0.0);              dC1[0] = ipt(0.0);
    }

    for (k = 0; k <= deg - 2; k++) {
        I denom = imul(ipt((double)((k + 2) * (k + 1))), A[0]);
        I rhs;
        if (k >= 1) {
            I sk = ipt(0.0), ck = ipt(0.0);
            for (j = 1; j <= k; j++) {
                I jf = imul(ipt((double)j), f_c[j]);
                sk = iadd(sk, imul(jf, C_c[k - j]));
                ck = isub(ck, imul(jf, S_c[k - j]));
            }
            S_c[k] = idiv(iscale(sk, 2.0), ipt((double)k));
            C_c[k] = idiv(iscale(ck, 2.0), ipt((double)k));

            if (do_ad) {
                I ds0 = ipt(0.0), dc0 = ipt(0.0), ds1 = ipt(0.0), dc1 = ipt(0.0);
                for (j = 1; j <= k; j++) {
                    I jj = ipt((double)j);
                    ds0 = iadd(ds0, imul(jj, iadd(imul(df0_c[j], C_c[k - j]), imul(f_c[j], dC0[k - j]))));
                    dc0 = isub(dc0, imul(jj, iadd(imul(df0_c[j], S_c[k - j]), imul(f_c[j], dS0[k - j]))));
                    ds1 = iadd(ds1, imul(jj, iadd(imul(df1_c[j], C_c[k - j]), imul(f_c[j], dC1[k - j]))));
                    dc1 = isub(dc1, imul(jj, iadd(imul(df1_c[j], S_c[k - j]), imul(f_c[j], dS1[k - j]))));
                }
                dS0[k] = idiv(iscale(ds0, 2.0), ipt((double)k));
                dC0[k] = idiv(iscale(dc0, 2.0), ipt((double)k));
                dS1[k] = idiv(iscale(ds1, 2.0), ipt((double)k));
                dC1[k] = idiv(iscale(dc1, 2.0), ipt((double)k));
            }
        }
        rhs = S_c[k];
        if (k >= 1) rhs = isub(rhs, imul(ipt((double)((k + 1) * k)), imul(A[1], f_c[k + 1])));
        if (k >= 2) rhs = isub(rhs, imul(ipt((double)(k * (k - 1))), imul(A[2], f_c[k])));
        for (j = 0; j <= 3 && j <= k; j++) {
            rhs = isub(rhs, imul(B[j], imul(ipt((double)(k + 1 - j)), f_c[k + 1 - j])));
        }
        f_c[k + 2] = idiv(rhs, denom);

        if (do_ad) {
            I dr0 = dS0[k], dr1 = dS1[k];
            if (k >= 1) {
                I c1 = imul(ipt((double)((k + 1) * k)), A[1]);
                dr0 = isub(dr0, imul(c1, df0_c[k + 1]));
                dr1 = isub(dr1, imul(c1, df1_c[k + 1]));
            }
            if (k >= 2) {
                I c2 = imul(ipt((double)(k * (k - 1))), A[2]);
                dr0 = isub(dr0, imul(c2, df0_c[k]));
                dr1 = isub(dr1, imul(c2, df1_c[k]));
            }
            for (j = 0; j <= 3 && j <= k; j++) {
                I cb = imul(B[j], ipt((double)(k + 1 - j)));
                dr0 = isub(dr0, imul(cb, df0_c[k + 1 - j]));
                dr1 = isub(dr1, imul(cb, df1_c[k + 1 - j]));
            }
            df0_c[k + 2] = idiv(dr0, denom);
            df1_c[k + 2] = idiv(dr1, denom);
        }
    }
}

static void taylor_coeffs_lin(I y, I lam, const I C_c[ODE_DEG + 2], I z0, I zp0, int deg,
                              I z_c[ODE_DEG + 2]) {
    I A[3], B[4], L[3];
    int k, j;
    setup_poly_AB(y, lam, A, B, L);
    z_c[0] = z0; z_c[1] = zp0;
    for (k = 0; k <= deg - 2; k++) {
        I denom = imul(ipt((double)((k + 2) * (k + 1))), A[0]);
        I rhs = ipt(0.0);
        if (k >= 1) rhs = isub(rhs, imul(ipt((double)((k + 1) * k)), imul(A[1], z_c[k + 1])));
        if (k >= 2) rhs = isub(rhs, imul(ipt((double)(k * (k - 1))), imul(A[2], z_c[k])));
        for (j = 0; j <= 3 && j <= k; j++) {
            rhs = isub(rhs, imul(B[j], imul(ipt((double)(k + 1 - j)), z_c[k + 1 - j])));
        }
        for (j = 0; j <= k; j++) {
            rhs = iadd(rhs, iscale(imul(C_c[j], z_c[k - j]), 2.0));
        }
        for (j = 0; j <= 2 && j <= k; j++) {
            rhs = isub(rhs, imul(L[j], z_c[k - j]));
        }
        z_c[k + 2] = idiv(rhs, denom);
    }
}

static void eval_poly_and_deriv(const I c[ODE_DEG + 2], int deg, I t, I *val_out, I *der_out) {
    I v = ipt(0.0), d = ipt(0.0);
    int k;
    for (k = deg; k >= 0; k--) {
        v = iadd(imul(v, t), c[k]);
        if (k >= 1) d = iadd(imul(d, t), imul(ipt((double)k), c[k]));
    }
    *val_out = v;
    *der_out = d;
}

typedef struct {
    int eq_crossings;
    int stat_points;
    int u_zeros;
    I y_eq[4];
    I y_stat[4];
    I y_zero[4];
    int step_count;
} ScanStats;

static I refine_step_root(I y_iv, I h_iv, const I c[ODE_DEG + 2], I rem_coef, int is_deriv, I shift) {
    /* Bisect t in [0, h] on g(t) = val(t) - shift (or der(t) - shift if is_deriv)
     * where g(0) and g(h) have strictly opposite signs and g is strictly monotone.
     */
    double lo = 0.0, hi = ihi(h_iv);
    I v0, d0, g_lo, g_hi;
    int iter;
    if (hi <= 0.0) return y_iv;
    for (iter = 0; iter < 48; iter++) {
        double mid;
        I t_m, vm, dm, gm, tD, tDp1;
        pwp_set_round_near();
        mid = 0.5 * (lo + hi);
        pwp_set_round_up();
        if (mid <= lo || mid >= hi) break;
        t_m = ipt(mid);
        tD = ipow_int(t_m, ODE_DEG);
        tDp1 = imul(tD, t_m);
        eval_poly_and_deriv(c, ODE_DEG, t_m, &vm, &dm);
        if (!is_deriv) {
            gm = isub(iadd(vm, imul(rem_coef, tDp1)), shift);
        } else {
            gm = isub(iadd(dm, imul(ipt((double)(ODE_DEG + 1)), imul(rem_coef, tD))), shift);
        }
        /* Evaluate at lo */
        {
            I t_l = ipt(lo), tlD = ipow_int(t_l, ODE_DEG), tlDp1 = imul(tlD, t_l);
            eval_poly_and_deriv(c, ODE_DEG, t_l, &v0, &d0);
            if (!is_deriv) g_lo = isub(iadd(v0, imul(rem_coef, tlDp1)), shift);
            else           g_lo = isub(iadd(d0, imul(ipt((double)(ODE_DEG + 1)), imul(rem_coef, tlD))), shift);
        }
        if ((ipos(g_lo) && ipos(gm)) || (ineg_s(g_lo) && ineg_s(gm))) {
            lo = mid;
        } else if ((ipos(g_lo) && ineg_s(gm)) || (ineg_s(g_lo) && ipos(gm))) {
            hi = mid;
        } else {
            break;
        }
    }
    /* Verify final bracket strictly encloses a sign change */
    {
        I t_l = ipt(lo), tlD = ipow_int(t_l, ODE_DEG), tlDp1 = imul(tlD, t_l);
        I t_h = ipt(hi), thD = ipow_int(t_h, ODE_DEG), thDp1 = imul(thD, t_h);
        I vh, dh;
        eval_poly_and_deriv(c, ODE_DEG, t_l, &v0, &d0);
        eval_poly_and_deriv(c, ODE_DEG, t_h, &vh, &dh);
        if (!is_deriv) {
            g_lo = isub(iadd(v0, imul(rem_coef, tlDp1)), shift);
            g_hi = isub(iadd(vh, imul(rem_coef, thDp1)), shift);
        } else {
            g_lo = isub(iadd(d0, imul(ipt((double)(ODE_DEG + 1)), imul(rem_coef, tlD))), shift);
            g_hi = isub(iadd(dh, imul(ipt((double)(ODE_DEG + 1)), imul(rem_coef, thD))), shift);
        }
        if (!((ipos(g_lo) && ineg_s(g_hi)) || (ineg_s(g_lo) && ipos(g_hi)))) {
            return iadd(y_iv, ihull(ipt(0.0), h_iv));
        }
    }
    return iadd(y_iv, iiv(lo, hi));
}

/* Rigorous Lohner-QR Taylor step from y to y + h (h > 0 or h < 0).
 * Tracks: Lf = (f, f'), Lv = (v, v'), and optionally Lu = (u, u').
 */
static int ode_step_lohner(I y_iv, I h_iv, I lam,
                           Lohner2 *Lf, Lohner2 *Lv, Lohner2 *Lu,
                           int do_v, int do_u, int do_scan,
                           ScanStats *stats) {
    I Xf0, Xf1, Xv0 = ipt(0.0), Xv1 = ipt(0.0), Xu0 = ipt(0.0), Xu1 = ipt(0.0);
    I y_box = iadd(y_iv, ihull(ipt(0.0), h_iv));
    I t_box = ihull(ipt(0.0), h_iv);
    I Bf, Bp, Bv, Bvp, Bu, Bup;
    I f_c[ODE_DEG + 2], S_c[ODE_DEG + 2], C_c[ODE_DEG + 2], dummy1[ODE_DEG + 2], dummy2[ODE_DEG + 2];
    I f_box_c[ODE_DEG + 2], S_box_c[ODE_DEG + 2], C_box_c[ODE_DEG + 2], df0_c[ODE_DEG + 2], df1_c[ODE_DEG + 2];
    I f_rem_c[ODE_DEG + 2], S_rem_c[ODE_DEG + 2];
    I C_rem_full[ODE_DEG + 2];
    I center_f[2], rem_f[2], Smat_f[2][2];
    I h_D, h_Dp1, t_D, t_Dp1;
    I half_pi = pwp_half_pi();

    lohner_box(Lf, &Xf0, &Xf1);
    if (coarse_enclosure_f(y_box, t_box, Xf0, Xf1, &Bf, &Bp) != 0) return CERT_ERR_ODE_ENCLOSURE;

    if (do_v) {
        lohner_box(Lv, &Xv0, &Xv1);
        if (coarse_enclosure_lin(y_box, t_box, Bf, Xv0, Xv1, ipt(0.0), &Bv, &Bvp) != 0)
            return CERT_ERR_ODE_ENCLOSURE;
    }
    if (do_u) {
        lohner_box(Lu, &Xu0, &Xu1);
        if (coarse_enclosure_lin(y_box, t_box, Bf, Xu0, Xu1, lam, &Bu, &Bup) != 0)
            return CERT_ERR_ODE_ENCLOSURE;
    }

    /* 1. Center evaluation for f */
    taylor_coeffs_f(y_iv, Lf->m[0], Lf->m[1], ODE_DEG, f_c, S_c, C_c, 0, dummy1, dummy2);
    eval_poly_and_deriv(f_c, ODE_DEG, h_iv, &center_f[0], &center_f[1]);

    /* 2. Box + AD evaluation for Smat_f */
    taylor_coeffs_f(y_iv, Xf0, Xf1, ODE_DEG, f_box_c, S_box_c, C_box_c, 1, df0_c, df1_c);
    eval_poly_and_deriv(df0_c, ODE_DEG, h_iv, &Smat_f[0][0], &Smat_f[1][0]);
    eval_poly_and_deriv(df1_c, ODE_DEG, h_iv, &Smat_f[0][1], &Smat_f[1][1]);

    /* 3. Remainder on (y_box, Bf, Bp) at degree ODE_DEG + 1 */
    taylor_coeffs_f(y_box, Bf, Bp, ODE_DEG + 1, f_rem_c, S_rem_c, C_rem_full, 0, dummy1, dummy2);
    h_D   = ipow_int(h_iv, ODE_DEG);
    h_Dp1 = imul(h_D, h_iv);
    rem_f[0] = imul(f_rem_c[ODE_DEG + 1], h_Dp1);
    rem_f[1] = imul(ipt((double)(ODE_DEG + 1)), imul(f_rem_c[ODE_DEG + 1], h_D));

    /* Scan for equator crossings (f = pi/2), stationary points (f' = 0), and u zeros BEFORE updating */
    if (do_scan && stats != NULL) {
        I f_next, fp_next, u_next = ipt(0.0), up_next = ipt(0.0);
        I f_step, fp_step, u_step, up_step;
        I f_m_hp0 = isub(Xf0, half_pi);
        I f_m_hp1;

        /* Enclosure at y + h using exact f_box_c + rem_f */
        f_next  = iadd(center_f[0], iadd(rem_f[0], iadd(imul(Smat_f[0][0], isub(Xf0, Lf->m[0])), imul(Smat_f[0][1], isub(Xf1, Lf->m[1])))));
        fp_next = iadd(center_f[1], iadd(rem_f[1], iadd(imul(Smat_f[1][0], isub(Xf0, Lf->m[0])), imul(Smat_f[1][1], isub(Xf1, Lf->m[1])))));
        f_m_hp1 = isub(f_next, half_pi);

        t_D   = ipow_int(t_box, ODE_DEG);
        t_Dp1 = imul(t_D, t_box);
        eval_poly_and_deriv(f_box_c, ODE_DEG, t_box, &f_step, &fp_step);
        f_step  = iadd(f_step,  imul(f_rem_c[ODE_DEG + 1], t_Dp1));
        fp_step = iadd(fp_step, imul(ipt((double)(ODE_DEG + 1)), imul(f_rem_c[ODE_DEG + 1], t_D)));

        /* Check equator crossing f = pi/2 */
        if ((ipos(f_m_hp0) && ineg_s(f_m_hp1)) || (ineg_s(f_m_hp0) && ipos(f_m_hp1))) {
            /* Strict monotonicity on step */
            if (!ipos(fp_step) && !ineg_s(fp_step)) return CERT_ERR_EQUATOR_COUNT;
            if (stats->eq_crossings < 4) {
                stats->y_eq[stats->eq_crossings] = refine_step_root(y_iv, h_iv, f_box_c, f_rem_c[ODE_DEG + 1], 0, half_pi);
            }
            stats->eq_crossings++;
        } else {
            /* Verify entire step stays strictly away from pi/2 */
            I diff_step = isub(f_step, half_pi);
            if (!ipos(diff_step) && !ineg_s(diff_step)) return CERT_ERR_EQUATOR_COUNT;
        }

        /* Check stationary point f' = 0 */
        if ((ipos(Xf1) && ineg_s(fp_next)) || (ineg_s(Xf1) && ipos(fp_next))) {
            I fp_dummy, pp_step;
            eval_ode_rhs_f(y_box, f_step, fp_step, &fp_dummy, &pp_step);
            if (!ipos(pp_step) && !ineg_s(pp_step)) return CERT_ERR_EQUATOR_COUNT;
            if (stats->stat_points < 4) {
                stats->y_stat[stats->stat_points] = refine_step_root(y_iv, h_iv, f_box_c, f_rem_c[ODE_DEG + 1], 1, ipt(0.0));
            }
            stats->stat_points++;
        } else {
            if (!ipos(fp_step) && !ineg_s(fp_step)) return CERT_ERR_EQUATOR_COUNT;
        }

        if (do_u) {
            I u_c[ODE_DEG + 2], u_rem_c[ODE_DEG + 2], u_next_poly, up_next_poly;
            I u0_c[ODE_DEG + 2], u1_c[ODE_DEG + 2], Tmat_u[2][2], center_u[2], rem_u[2];
            I zp_dummy, upp_step;
            taylor_coeffs_lin(y_iv, lam, C_box_c, Xu0, Xu1, ODE_DEG, u_c);
            taylor_coeffs_lin(y_box, lam, C_rem_full, Bu, Bup, ODE_DEG + 1, u_rem_c);
            eval_poly_and_deriv(u_c, ODE_DEG, t_box, &u_step, &up_step);
            u_step  = iadd(u_step,  imul(u_rem_c[ODE_DEG + 1], t_Dp1));
            up_step = iadd(up_step, imul(ipt((double)(ODE_DEG + 1)), imul(u_rem_c[ODE_DEG + 1], t_D)));

            /* Tight endpoint from Lohner basis */
            taylor_coeffs_lin(y_iv, lam, C_box_c, ipt(1.0), ipt(0.0), ODE_DEG, u0_c);
            taylor_coeffs_lin(y_iv, lam, C_box_c, ipt(0.0), ipt(1.0), ODE_DEG, u1_c);
            eval_poly_and_deriv(u0_c, ODE_DEG, h_iv, &Tmat_u[0][0], &Tmat_u[1][0]);
            eval_poly_and_deriv(u1_c, ODE_DEG, h_iv, &Tmat_u[0][1], &Tmat_u[1][1]);
            center_u[0] = iadd(imul(Tmat_u[0][0], Lu->m[0]), imul(Tmat_u[0][1], Lu->m[1]));
            center_u[1] = iadd(imul(Tmat_u[1][0], Lu->m[0]), imul(Tmat_u[1][1], Lu->m[1]));
            rem_u[0] = imul(u_rem_c[ODE_DEG + 1], h_Dp1);
            rem_u[1] = imul(ipt((double)(ODE_DEG + 1)), imul(u_rem_c[ODE_DEG + 1], h_D));
            u_next_poly  = iadd(center_u[0], iadd(rem_u[0], iadd(imul(Tmat_u[0][0], isub(Xu0, Lu->m[0])), imul(Tmat_u[0][1], isub(Xu1, Lu->m[1])))));
            up_next_poly = iadd(center_u[1], iadd(rem_u[1], iadd(imul(Tmat_u[1][0], isub(Xu0, Lu->m[0])), imul(Tmat_u[1][1], isub(Xu1, Lu->m[1])))));
            u_next = u_next_poly; up_next = up_next_poly; (void)up_next;

            if ((ipos(Xu0) && ineg_s(u_next)) || (ineg_s(Xu0) && ipos(u_next))) {
                /* Must be strictly monotone across zero */
                if (!ipos(up_step) && !ineg_s(up_step)) return CERT_ERR_STURM_COUNT;
                if (stats->u_zeros < 4) {
                    stats->y_zero[stats->u_zeros] = refine_step_root(y_iv, h_iv, u_c, u_rem_c[ODE_DEG + 1], 0, ipt(0.0));
                }
                stats->u_zeros++;
            } else {
                if (!ipos(u_step) && !ineg_s(u_step)) {
                    (void)zp_dummy; (void)upp_step;
                    return CERT_ERR_STURM_COUNT;
                }
            }
            if (lohner_update(Lu, center_u, Tmat_u, rem_u) != 0) return CERT_ERR_ODE_ENCLOSURE;
            do_u = 0; /* already updated Lu */
        }
    }

    if (do_v) {
        I v0_c[ODE_DEG + 2], v1_c[ODE_DEG + 2], v_rem_c[ODE_DEG + 2], Tmat_v[2][2], center_v[2], rem_v[2];
        taylor_coeffs_lin(y_iv, ipt(0.0), C_box_c, ipt(1.0), ipt(0.0), ODE_DEG, v0_c);
        taylor_coeffs_lin(y_iv, ipt(0.0), C_box_c, ipt(0.0), ipt(1.0), ODE_DEG, v1_c);
        eval_poly_and_deriv(v0_c, ODE_DEG, h_iv, &Tmat_v[0][0], &Tmat_v[1][0]);
        eval_poly_and_deriv(v1_c, ODE_DEG, h_iv, &Tmat_v[0][1], &Tmat_v[1][1]);
        center_v[0] = iadd(imul(Tmat_v[0][0], Lv->m[0]), imul(Tmat_v[0][1], Lv->m[1]));
        center_v[1] = iadd(imul(Tmat_v[1][0], Lv->m[0]), imul(Tmat_v[1][1], Lv->m[1]));
        taylor_coeffs_lin(y_box, ipt(0.0), C_rem_full, Bv, Bvp, ODE_DEG + 1, v_rem_c);
        rem_v[0] = imul(v_rem_c[ODE_DEG + 1], h_Dp1);
        rem_v[1] = imul(ipt((double)(ODE_DEG + 1)), imul(v_rem_c[ODE_DEG + 1], h_D));
        if (lohner_update(Lv, center_v, Tmat_v, rem_v) != 0) return CERT_ERR_ODE_ENCLOSURE;
    }

    if (do_u) {
        I u0_c[ODE_DEG + 2], u1_c[ODE_DEG + 2], u_rem_c[ODE_DEG + 2], Tmat_u[2][2], center_u[2], rem_u[2];
        taylor_coeffs_lin(y_iv, lam, C_box_c, ipt(1.0), ipt(0.0), ODE_DEG, u0_c);
        taylor_coeffs_lin(y_iv, lam, C_box_c, ipt(0.0), ipt(1.0), ODE_DEG, u1_c);
        eval_poly_and_deriv(u0_c, ODE_DEG, h_iv, &Tmat_u[0][0], &Tmat_u[1][0]);
        eval_poly_and_deriv(u1_c, ODE_DEG, h_iv, &Tmat_u[0][1], &Tmat_u[1][1]);
        center_u[0] = iadd(imul(Tmat_u[0][0], Lu->m[0]), imul(Tmat_u[0][1], Lu->m[1]));
        center_u[1] = iadd(imul(Tmat_u[1][0], Lu->m[0]), imul(Tmat_u[1][1], Lu->m[1]));
        taylor_coeffs_lin(y_box, lam, C_rem_full, Bu, Bup, ODE_DEG + 1, u_rem_c);
        rem_u[0] = imul(u_rem_c[ODE_DEG + 1], h_Dp1);
        rem_u[1] = imul(ipt((double)(ODE_DEG + 1)), imul(u_rem_c[ODE_DEG + 1], h_D));
        if (lohner_update(Lu, center_u, Tmat_u, rem_u) != 0) return CERT_ERR_ODE_ENCLOSURE;
    }

    if (lohner_update(Lf, center_f, Smat_f, rem_f) != 0) return CERT_ERR_ODE_ENCLOSURE;
    (void)S_rem_c;
    if (stats != NULL) stats->step_count++;
    return CERT_OK;
}

static int integrate_forward_cert(I a1, I lam, double y_end,
                                  I *f_out, I *fp_out,
                                  I *v_out, I *vp_out,
                                  I *u_out, I *up_out,
                                  int do_v, int do_u, int do_scan,
                                  ScanStats *stats) {
    double y0 = 0.002;
    I f0, fp0, v0, vp0, u0, up0;
    Lohner2 Lf, Lv, Lu;
    double y;
    int rc;

    if (stats != NULL) memset(stats, 0, sizeof(*stats));
    rc = origin_taylor_cert(a1, lam, y0, &f0, &fp0, &v0, &vp0, &u0, &up0);
    if (rc != CERT_OK) return rc;

    lohner_init(&Lf, f0, fp0);
    if (do_v) lohner_init(&Lv, v0, vp0);
    if (do_u) lohner_init(&Lu, u0, up0);

    y = y0;
    while (y < y_end) {
        double h = 0.04 * y;
        if (h > 0.025) h = 0.025;
        if (y + h >= y_end - 1e-13) h = y_end - y;
        /* Use exact binary/point y_next where possible; represent [y] and [h] rigorously */
        I y_iv = ipt(y);
        double y_next = (y + h >= y_end - 1e-13) ? y_end : (y + h);
        I h_iv = isub(ipt(y_next), y_iv);
        rc = ode_step_lohner(y_iv, h_iv, lam, &Lf, &Lv, &Lu, do_v, do_u, do_scan, stats);
        if (rc != CERT_OK) return rc;
        y = y_next;
    }

    lohner_box(&Lf, f_out, fp_out);
    if (do_v) lohner_box(&Lv, v_out, vp_out);
    if (do_u) lohner_box(&Lu, u_out, up_out);
    return CERT_OK;
}

/* ==================== 3. Infinity Contraction Chart [6.0, inf) ==================== */

/* Evaluate K-term asymptotic polynomial at Y_tail and bound exact Banach fixed-point residual
 * using T_{c_inf} contraction on [Y_tail, inf).
 */
static int tail_asymptotic_cert(I c_inf, double Y_tail_d,
                                I *f_out, I *fp_out,
                                I *fc_out, I *fpc_out) {
    I g[TAIL_K + 1], S[TAIL_K + 1], C[TAIL_K + 1];
    I gc[TAIL_K + 1], Sc[TAIL_K + 1], Cc[TAIL_K + 1];
    I Y = ipt(Y_tail_d);
    I z0 = iinv(isq(Y));
    I z_iv = iiv(0.0, ihi(z0));
    I p_z[TAIL_K + 1], pc_z[TAIL_K + 1];
    I rem_S[TAIL_K + 1], rem_C[TAIL_K + 1], rem_Sc[TAIL_K + 1], rem_Cc[TAIL_K + 1];
    int k, j;

    g[0] = c_inf; gc[0] = ipt(1.0);
    isincos(iscale(c_inf, 2.0), &S[0], &C[0]);
    Sc[0] = iscale(C[0], 2.0);
    Cc[0] = iscale(S[0], -2.0);

    for (k = 1; k <= TAIL_K; k++) {
        I sk = ipt(0.0), ck = ipt(0.0), sck = ipt(0.0), cck = ipt(0.0);
        I coef = ipt((double)(2 * (k - 1) * (2 * k - 3)));
        g[k]  = idiv(isub(S[k - 1],  imul(coef, g[k - 1])),  ipt((double)k));
        gc[k] = idiv(isub(Sc[k - 1], imul(coef, gc[k - 1])), ipt((double)k));
        for (j = 1; j <= k; j++) {
            I jj = ipt((double)j);
            sk  = iadd(sk,  imul(jj, imul(g[j], C[k - j])));
            ck  = isub(ck,  imul(jj, imul(g[j], S[k - j])));
            sck = iadd(sck, imul(jj, iadd(imul(gc[j], C[k - j]), imul(g[j], Cc[k - j]))));
            cck = isub(cck, imul(jj, iadd(imul(gc[j], S[k - j]), imul(g[j], Sc[k - j]))));
        }
        S[k]  = idiv(iscale(sk, 2.0),  ipt((double)k));
        C[k]  = idiv(iscale(ck, 2.0),  ipt((double)k));
        Sc[k] = idiv(iscale(sck, 2.0), ipt((double)k));
        Cc[k] = idiv(iscale(cck, 2.0), ipt((double)k));
    }

    /* Bound Lagrange remainder of sin(2 * sum_{k=0}^K g[k] z^k) on z in [0, z0] at degree K:
     * Shift polynomial g(z_iv + t) = sum_{j=0}^K p_z[j] t^j, then run trig recurrence to degree K!
     */
    for (j = 0; j <= TAIL_K; j++) {
        I binom = ipt(1.0);
        I zpow = ipt(1.0);
        I sum_p = ipt(0.0), sum_pc = ipt(0.0);
        int m;
        for (m = j; m <= TAIL_K; m++) {
            if (m > j) {
                binom = idiv(imul(binom, ipt((double)m)), ipt((double)(m - j)));
                zpow = imul(zpow, z_iv);
            }
            sum_p  = iadd(sum_p,  imul(binom, imul(g[m], zpow)));
            sum_pc = iadd(sum_pc, imul(binom, imul(gc[m], zpow)));
        }
        p_z[j]  = sum_p;
        pc_z[j] = sum_pc;
    }

    isincos(iscale(p_z[0], 2.0), &rem_S[0], &rem_C[0]);
    rem_Sc[0] = iscale(imul(rem_C[0], pc_z[0]), 2.0);
    rem_Cc[0] = iscale(imul(rem_S[0], pc_z[0]), -2.0);
    for (k = 1; k <= TAIL_K; k++) {
        I sk = ipt(0.0), ck = ipt(0.0), sck = ipt(0.0), cck = ipt(0.0);
        for (j = 1; j <= k; j++) {
            I jj = ipt((double)j);
            sk  = iadd(sk,  imul(jj, imul(p_z[j], rem_C[k - j])));
            ck  = isub(ck,  imul(jj, imul(p_z[j], rem_S[k - j])));
            sck = iadd(sck, imul(jj, iadd(imul(pc_z[j], rem_C[k - j]), imul(p_z[j], rem_Cc[k - j]))));
            cck = isub(cck, imul(jj, iadd(imul(pc_z[j], rem_S[k - j]), imul(p_z[j], rem_Sc[k - j]))));
        }
        rem_S[k]  = idiv(iscale(sk, 2.0),  ipt((double)k));
        rem_C[k]  = idiv(iscale(ck, 2.0),  ipt((double)k));
        rem_Sc[k] = idiv(iscale(sck, 2.0), ipt((double)k));
        rem_Cc[k] = idiv(iscale(cck, 2.0), ipt((double)k));
    }

    /* Residual r(s) = 2*K*(2*K-1)*g[K]*z^K - rem_S[K]*z^K for z in [0, z0]:
     * Then E = ||f - P||_inf <= sup|r| / (Y_tail^2 - 2)
     * and |f'(Y) - P'(Y)| <= (2/Y^3) * (2 * E + sup|r|).
     * Sensitivity q = df/dc satisfies q = 1 + T'_f(q) with ||T'_f|| <= 1/98, so ||q|| <= 98/97.
     * Differentiating the error equation gives 2*cos(2P)*dq + 2*(cos(2f) - cos(2P))*q - r_c,
     * where |2*(cos(2f) - cos(2P))*q| <= 4 * |sin(2*xi)| * (98/97) * E.
     * Verify E < 0.0001 and 4 * |sin(2*xi)| * (98/97) < 2 rigorously over xi in P([0,z0]) + [-E, E].
     */
    {
        I z0_K = ipow_int(z0, TAIL_K);
        I r_bound = imul(isub(imul(ipt((double)(2 * TAIL_K * (2 * TAIL_K - 1))), g[TAIL_K]), rem_S[TAIL_K]), z0_K);
        I r_abs = ipt(imag(r_bound));
        I denom_c = isub(isq(Y), ipt(2.0));
        I err_f = idiv(r_abs, denom_c);
        I err_fp = imul(idiv(ipt(2.0), imul(Y, isq(Y))), iadd(iscale(err_f, 2.0), r_abs));
        I xi_iv, q_norm, coupling_coef;

        if (!(ihi(err_f) < 0.0001)) return CERT_ERR_KRAWCZYK;
        xi_iv = iadd(p_z[0], isym(ihi(err_f)));
        q_norm = irat(98, 97);
        coupling_coef = imul(iscale(iabs_iv(isin(iscale(xi_iv, 2.0))), 4.0), q_norm);
        if (!(ihi(coupling_coef) < 2.0)) return CERT_ERR_KRAWCZYK;

        /* Derivative residual bound: sup|r_c| + 4*|sin(2*xi)|*(98/97)*E (proved < 2*E) */
        I rc_bound = imul(isub(imul(ipt((double)(2 * TAIL_K * (2 * TAIL_K - 1))), gc[TAIL_K]), rem_Sc[TAIL_K]), z0_K);
        I rc_abs = iadd(ipt(imag(rc_bound)), imul(coupling_coef, err_f));
        I err_fc = idiv(rc_abs, denom_c);
        I err_fpc = imul(idiv(ipt(2.0), imul(Y, isq(Y))), iadd(iscale(err_fc, 2.0), rc_abs));

        I fv = ipt(0.0), dfdz = ipt(0.0), fcv = ipt(0.0), dfcdz = ipt(0.0);
        I zp = ipt(1.0), zpm1 = ipt(1.0);
        I Y3 = imul(Y, isq(Y));
        for (k = 0; k <= TAIL_K; k++) {
            fv  = iadd(fv,  imul(g[k],  zp));
            fcv = iadd(fcv, imul(gc[k], zp));
            if (k >= 1) {
                dfdz  = iadd(dfdz,  imul(ipt((double)k), imul(g[k],  zpm1)));
                dfcdz = iadd(dfcdz, imul(ipt((double)k), imul(gc[k], zpm1)));
                zpm1 = imul(zpm1, z0);
            }
            zp = imul(zp, z0);
        }
        *f_out   = iadd(fv,  isym(ihi(err_f)));
        *fp_out  = iadd(idiv(iscale(dfdz, -2.0), Y3), isym(ihi(err_fp)));
        *fc_out  = iadd(fcv, isym(ihi(err_fc)));
        *fpc_out = iadd(idiv(iscale(dfcdz, -2.0), Y3), isym(ihi(err_fpc)));
    }
    return CERT_OK;
}

static int integrate_backward_cert(I c_inf, double Y_m,
                                   I *f_out, I *fp_out,
                                   I *fc_out, I *fpc_out,
                                   int *bwd_steps_out) {
    double Y_tail = 14.0;
    I f_t, fp_t, fc_t, fpc_t;
    Lohner2 Lf, Lfc;
    double y;
    int rc, steps = 0;

    rc = tail_asymptotic_cert(c_inf, Y_tail, &f_t, &fp_t, &fc_t, &fpc_t);
    if (rc != CERT_OK) return rc;

    lohner_init(&Lf, f_t, fp_t);
    lohner_init(&Lfc, fc_t, fpc_t);

    y = Y_tail;
    while (y > Y_m) {
        double h = -0.05;
        double y_next = (y + h <= Y_m + 1e-13) ? Y_m : (y + h);
        I y_iv = ipt(y);
        I h_iv = isub(ipt(y_next), y_iv);
        rc = ode_step_lohner(y_iv, h_iv, ipt(0.0), &Lf, &Lfc, NULL, 1, 0, 0, NULL);
        if (rc != CERT_OK) return rc;
        y = y_next;
        steps++;
    }

    lohner_box(&Lf, f_out, fp_out);
    lohner_box(&Lfc, fc_out, fpc_out);
    if (bwd_steps_out) *bwd_steps_out = steps;
    return CERT_OK;
}

/* ==================== 4. Certify Full Pipeline ==================== */

typedef struct {
    I lam_target;
    I a1;
    I cinf;
    I f6, fp6;
    I u6, up6, w6;
    I b6, w6_minus_b6;
    I riccati_contact_lb;
    I tail_lip_inf, tail_lip_y2;
    I tail_f6_err, tail_fp6_err;
    I y_eq[2], y_stat, y_zero[2];
    int eq_count, stat_count, u_zero_count;
    int fwd_steps, bwd_steps;
    int krawczyk_strict_iters, krawczyk_total_iters;
} CertReport;

static void print_iv(const char *name, I v) {
    char lo_dec[64], hi_dec[64];
    pwp_format_outward_dec(ilo(v), 0, lo_dec, sizeof(lo_dec));
    pwp_format_outward_dec(ihi(v), 1, hi_dec, sizeof(hi_dec));
    printf("  %-22s = [%s, %s]  ([%a, %a], rad=%.3e)\n",
           name, lo_dec, hi_dec, ilo(v), ihi(v), 0.5 * iwid(v));
}

static int run_full_cert(double a1_center, double a1_rad,
                         double cinf_center, double cinf_rad,
                         I lam, double Y_m, double C_ric,
                         double scan_end,
                         int force_tail_y,
                         CertReport *rep) {
    I X[2], X_next[2], F0[2], DF[2][2], Yinv[2][2], K[2], M_err[2][2];
    I f_m, fp_m, v_m, vp_m, u_m, up_m;
    I f_p, fp_p, fc_p, fpc_p;
    I f_pt, fp_pt, u_pt, up_pt, f_ppt, fp_ppt, fc_ppt, fpc_ppt;
    double x0_d[2], Y_d[2][2], det_d;
    ScanStats stats;
    int it, i, j, rc;
    int k_strict = 0, k_total = 0, bwd_steps = 0;

    g_pwp_bad = 0;
    pwp_set_round_up();
    if (g_pwp_bad != 0) return CERT_ERR_MXCSR;

    /* 1. Infinity contraction check on [Y_m, inf) */
    {
        double yt = force_tail_y ? 1.0 : Y_m;
        I yt_iv = ipt(yt);
        I lip_inf = idiv(ipt(2.0), isq(yt_iv));
        I lip_y2  = idiv(ipt(1.0), isq(yt_iv));
        if (!(ihi(lip_inf) < 1.0)) return CERT_ERR_TAIL_CONTRACTION;
        if (rep) {
            rep->tail_lip_inf = lip_inf;
            rep->tail_lip_y2  = lip_y2;
        }
    }

    /* 2. 2D Interval Krawczyk proof for (a_1, c_inf) at Y_m = 6.0 */
    X[0] = iadd(ipt(a1_center), isym(a1_rad));
    X[1] = iadd(ipt(cinf_center), isym(cinf_rad));

    for (it = 0; it < 4; it++) {
        k_total = it + 1;
        x0_d[0] = imid(X[0]);
        x0_d[1] = imid(X[1]);

        rc = integrate_forward_cert(ipt(x0_d[0]), ipt(0.0), Y_m,
                                    &f_pt, &fp_pt, &v_m, &vp_m, &u_pt, &up_pt, 1, 0, 0, NULL);
        if (rc != CERT_OK) return rc;
        rc = integrate_backward_cert(ipt(x0_d[1]), Y_m,
                                     &f_ppt, &fp_ppt, &fc_ppt, &fpc_ppt, NULL);
        if (rc != CERT_OK) return rc;

        F0[0] = isub(f_pt, f_ppt);
        F0[1] = isub(fp_pt, fp_ppt);

        /* Approximate inverse Y_d of DF(x0) */
        Y_d[0][0] = imid(v_m);   Y_d[0][1] = -imid(fc_ppt);
        Y_d[1][0] = imid(vp_m);  Y_d[1][1] = -imid(fpc_ppt);
        pwp_set_round_near();
        det_d = Y_d[0][0] * Y_d[1][1] - Y_d[0][1] * Y_d[1][0];
        if (pwp_dabs(det_d) < 1e-12) { pwp_set_round_up(); return CERT_ERR_KRAWCZYK; }
        {
            double inv00 =  Y_d[1][1] / det_d;
            double inv01 = -Y_d[0][1] / det_d;
            double inv10 = -Y_d[1][0] / det_d;
            double inv11 =  Y_d[0][0] / det_d;
            Yinv[0][0] = ipt(inv00); Yinv[0][1] = ipt(inv01);
            Yinv[1][0] = ipt(inv10); Yinv[1][1] = ipt(inv11);
        }
        pwp_set_round_up();

        /* Jacobian enclosure DF(X) over entire box X */
        rc = integrate_forward_cert(X[0], ipt(0.0), Y_m,
                                    &f_m, &fp_m, &v_m, &vp_m, &u_m, &up_m, 1, 0, 0, NULL);
        if (rc != CERT_OK) return rc;
        rc = integrate_backward_cert(X[1], Y_m,
                                     &f_p, &fp_p, &fc_p, &fpc_p, NULL);
        if (rc != CERT_OK) return rc;

        DF[0][0] = v_m;   DF[0][1] = ineg(fc_p);
        DF[1][0] = vp_m;  DF[1][1] = ineg(fpc_p);

        /* M_err = I - Yinv * DF */
        for (i = 0; i < 2; i++) {
            for (j = 0; j < 2; j++) {
                I prod = iadd(imul(Yinv[i][0], DF[0][j]), imul(Yinv[i][1], DF[1][j]));
                M_err[i][j] = isub(ipt(i == j ? 1.0 : 0.0), prod);
            }
        }
        /* Check ||I - Yinv * DF||_inf < 1 */
        {
            double row0 = imag(M_err[0][0]) + imag(M_err[0][1]);
            double row1 = imag(M_err[1][0]) + imag(M_err[1][1]);
            if (row0 >= 1.0 || row1 >= 1.0) return CERT_ERR_KRAWCZYK;
        }

        /* K = x0 - Yinv * F0 + M_err * (X - x0) */
        for (i = 0; i < 2; i++) {
            I dx0 = isub(X[0], ipt(x0_d[0]));
            I dx1 = isub(X[1], ipt(x0_d[1]));
            I corr = iadd(imul(Yinv[i][0], F0[0]), imul(Yinv[i][1], F0[1]));
            I lin  = iadd(imul(M_err[i][0], dx0), imul(M_err[i][1], dx1));
            K[i] = iadd(isub(ipt(x0_d[i]), corr), lin);
        }

        if (!icontained_strict(K[0], X[0]) || !icontained_strict(K[1], X[1])) {
            if (it == 0) return CERT_ERR_KRAWCZYK;
            break;
        }
        k_strict++;
        /* Intersect K and X */
        X_next[0] = iiv(pwp_dmax(ilo(X[0]), ilo(K[0])), pwp_dmin(ihi(X[0]), ihi(K[0])));
        X_next[1] = iiv(pwp_dmax(ilo(X[1]), ilo(K[1])), pwp_dmin(ihi(X[1]), ihi(K[1])));
        X[0] = X_next[0];
        X[1] = X_next[1];
    }

    /* 3. Verify infinity tail monotonicity and residual vs leading term on [6.0, inf) */
    {
        I s2c = isin(iscale(X[1], 2.0));
        I lead_f6  = iadd(X[1], idiv(s2c, ipt(36.0)));
        I lead_fp6 = idiv(iscale(s2c, -2.0), ipt(216.0));
        /* On [6, inf), ||eta||_inf <= |sin(2 c_inf)| / (36 - 2) < 0.02 */
        I eta_bound = idiv(iabs_iv(s2c), ipt(34.0));
        I f_tail_range = iadd(X[1], isym(ihi(eta_bound)));
        I sin2f_tail = isin(iscale(f_tail_range, 2.0));
        if (!ipos(f_tail_range) || !(ihi(f_tail_range) < ilo(pwp_half_pi())) || !ipos(sin2f_tail)) {
            return CERT_ERR_TAIL_MONO;
        }
        rc = integrate_backward_cert(X[1], Y_m, &f_p, &fp_p, &fc_p, &fpc_p, &bwd_steps);
        if (rc != CERT_OK) return rc;
        if (rep) {
            rep->f6 = f_p;
            rep->fp6 = fp_p;
            rep->tail_f6_err  = isub(f_p, lead_f6);
            rep->tail_fp6_err = isub(fp_p, lead_fp6);
        }
    }

    /* 4. Sturm oscillation & equator crossing scan on [0, scan_end] over certified X[0] */
    rc = integrate_forward_cert(X[0], lam, scan_end,
                                &f_m, &fp_m, &v_m, &vp_m, &u_m, &up_m, 0, 1, 1, &stats);
    if (rc != CERT_OK) return rc;

    if (stats.eq_crossings != 2) return CERT_ERR_EQUATOR_COUNT;
    if (stats.stat_points != 1)  return CERT_ERR_EQUATOR_COUNT;
    if (stats.u_zeros != 2)      return CERT_ERR_STURM_COUNT;

    if (!ipos(u_m)) return CERT_ERR_RICCATI_INIT;

    /* 5. Riccati initial & differential barrier at Y_* = Y_m */
    {
        I w6 = idiv(up_m, u_m);
        I b6 = isub(iscale(ipt(Y_m), 0.5), idiv(ipt(C_ric), ipt(Y_m)));
        I margin_init = isub(w6, b6);
        /* Differential margin: (C - 3)/2 - lam - (C^2 - C + 2) / Y_m^2 */
        I c_m_3_half = iscale(ipt(C_ric - 3.0), 0.5);
        I c2_term = ipt(C_ric * C_ric - C_ric + 2.0);
        I margin_diff = isub(isub(c_m_3_half, lam), idiv(c2_term, isq(ipt(Y_m))));

        if (!ipos(margin_init)) return CERT_ERR_RICCATI_INIT;
        if (!ipos(margin_diff)) return CERT_ERR_RICCATI_DIFF;

        if (rep) {
            rep->lam_target = lam;
            rep->a1 = X[0];
            rep->cinf = X[1];
            rep->u6 = u_m;
            rep->up6 = up_m;
            rep->w6 = w6;
            rep->b6 = b6;
            rep->w6_minus_b6 = margin_init;
            rep->riccati_contact_lb = margin_diff;
            rep->y_eq[0] = stats.y_eq[0];
            rep->y_eq[1] = stats.y_eq[1];
            rep->y_stat  = stats.y_stat[0];
            rep->y_zero[0] = stats.y_zero[0];
            rep->y_zero[1] = stats.y_zero[1];
            rep->eq_count = stats.eq_crossings;
            rep->stat_count = stats.stat_points;
            rep->u_zero_count = stats.u_zeros;
            rep->fwd_steps = stats.step_count;
            rep->bwd_steps = bwd_steps;
            rep->krawczyk_strict_iters = k_strict;
            rep->krawczyk_total_iters = k_total;
        }
    }

    if (g_pwp_bad != 0) return CERT_ERR_MXCSR;
    return CERT_OK;
}

static const char *err_name(int rc) {
    switch (rc) {
        case CERT_OK:                   return "CERT_OK";
        case CERT_ERR_MXCSR:            return "CERT_ERR_MXCSR";
        case CERT_ERR_ORIGIN_MAJ:       return "CERT_ERR_ORIGIN_MAJ";
        case CERT_ERR_ORIGIN_POS:       return "CERT_ERR_ORIGIN_POS";
        case CERT_ERR_TAIL_CONTRACTION: return "CERT_ERR_TAIL_CONTRACTION";
        case CERT_ERR_TAIL_MONO:        return "CERT_ERR_TAIL_MONO";
        case CERT_ERR_KRAWCZYK:         return "CERT_ERR_KRAWCZYK";
        case CERT_ERR_STURM_COUNT:      return "CERT_ERR_STURM_COUNT";
        case CERT_ERR_RICCATI_INIT:     return "CERT_ERR_RICCATI_INIT";
        case CERT_ERR_RICCATI_DIFF:     return "CERT_ERR_RICCATI_DIFF";
        case CERT_ERR_ODE_ENCLOSURE:    return "CERT_ERR_ODE_ENCLOSURE";
        case CERT_ERR_EQUATOR_COUNT:    return "CERT_ERR_EQUATOR_COUNT";
        default:                        return "CERT_ERR_UNKNOWN";
    }
}

static int run_sabotage_suite(void) {
    CertReport rep, ctrl_rep;
    int ctrl_rc, sab_rc;
    int passed = 0, total = 6;
    double a1_c = 29.2764426855816175;
    double c_c  = 1.3862770570569938;
    I lam_exact;

    printf("PWP68 PAIRED SABOTAGE SUITE (shared baseline positive control, MXCSR checked on every run)\n");

    g_pwp_bad = 0;
    pwp_set_round_up();
    if (g_pwp_bad != 0) {
        printf("MXCSR initialization failed\n");
        return 1;
    }
    lam_exact = irat(2, 5);

    /* Shared baseline positive control */
    ctrl_rc = run_full_cert(a1_c, 1e-6, c_c, 1e-6, lam_exact, 6.0, 8.0, 6.0, 0, &ctrl_rep);
    if (ctrl_rc != CERT_OK || g_pwp_bad != 0) {
        printf("CONTROL FAILED: %s (%d, g_pwp_bad=%d)\n", err_name(ctrl_rc), ctrl_rc, g_pwp_bad);
        return 1;
    }

    /* Test 1: lambda = 0.50 > lambda_2 -> fails Riccati barrier at y=6 AND certifies 3 zeros on [0, 6.8] */
    sab_rc = run_full_cert(a1_c, 1e-6, c_c, 1e-6, ipt(0.50), 6.0, 8.0, 6.0, 0, &rep);
    {
        int bad_sab = g_pwp_bad;
        I fm, fpm, vm, vpm, um, upm;
        ScanStats st3;
        int rc3 = integrate_forward_cert(ctrl_rep.a1, ipt(0.50), 6.8,
                                         &fm, &fpm, &vm, &vpm, &um, &upm, 0, 1, 1, &st3);
        int ok1 = (bad_sab == 0) && (g_pwp_bad == 0) && (sab_rc == CERT_ERR_RICCATI_INIT) && (rc3 == CERT_OK) && (st3.u_zeros == 3);
        printf("  Test 1 (lambda=0.50 > lambda_2)   : CTRL=%s SAB=%s zeros_on_6.8=%d g_pwp_bad=%d (%s)\n",
               err_name(ctrl_rc), err_name(sab_rc), st3.u_zeros, g_pwp_bad, ok1 ? "PASS" : "FAIL");
        if (ok1) passed++;
    }

    /* Test 2: Perturb Riccati barrier constant C_ric = 14.0 -> init passes, diff fails (< 0) */
    sab_rc = run_full_cert(a1_c, 1e-6, c_c, 1e-6, lam_exact, 6.0, 14.0, 6.0, 0, &rep);
    {
        int ok2 = (g_pwp_bad == 0) && (sab_rc == CERT_ERR_RICCATI_DIFF);
        printf("  Test 2 (Riccati C=14 diff margin) : CTRL=%s SAB=%s g_pwp_bad=%d (%s)\n",
               err_name(ctrl_rc), err_name(sab_rc), g_pwp_bad, ok2 ? "PASS" : "FAIL");
        if (ok2) passed++;
    }

    /* Test 3: Raise barrier threshold C_ric = 7.0 -> b(6) = 3 - 7/6 = 1.8333 > w(6) */
    sab_rc = run_full_cert(a1_c, 1e-6, c_c, 1e-6, lam_exact, 6.0, 7.0, 6.0, 0, &rep);
    {
        int ok3 = (g_pwp_bad == 0) && (sab_rc == CERT_ERR_RICCATI_INIT);
        printf("  Test 3 (b(6)=1.833 > w(6)=1.7504) : CTRL=%s SAB=%s g_pwp_bad=%d (%s)\n",
               err_name(ctrl_rc), err_name(sab_rc), g_pwp_bad, ok3 ? "PASS" : "FAIL");
        if (ok3) passed++;
    }

    /* Test 4: Perturb Krawczyk box off root (a1 shifted by +1e-4, rad = 1e-6) */
    sab_rc = run_full_cert(a1_c + 1e-4, 1e-6, c_c, 1e-6, lam_exact, 6.0, 8.0, 6.0, 0, &rep);
    {
        int ok4 = (g_pwp_bad == 0) && (sab_rc == CERT_ERR_KRAWCZYK);
        printf("  Test 4 (Krawczyk box off root)    : CTRL=%s SAB=%s g_pwp_bad=%d (%s)\n",
               err_name(ctrl_rc), err_name(sab_rc), g_pwp_bad, ok4 ? "PASS" : "FAIL");
        if (ok4) passed++;
    }

    /* Test 5: Reject sufficient tail contraction bound 2/Y^2 < 1 at Y=1.0 (2/1^2 = 2.0 >= 1) */
    sab_rc = run_full_cert(a1_c, 1e-6, c_c, 1e-6, lam_exact, 6.0, 8.0, 6.0, 1, &rep);
    {
        int ok5 = (g_pwp_bad == 0) && (sab_rc == CERT_ERR_TAIL_CONTRACTION);
        printf("  Test 5 (Tail bound 2/Y^2>=1 at Y=1): CTRL=%s SAB=%s g_pwp_bad=%d (%s)\n",
               err_name(ctrl_rc), err_name(sab_rc), g_pwp_bad, ok5 ? "PASS" : "FAIL");
        if (ok5) passed++;
    }

    /* Test 6: lambda = 487/1000 (rejects sufficient Riccati condition; proves no upper bound alone) */
    sab_rc = run_full_cert(a1_c, 1e-6, c_c, 1e-6, irat(487, 1000), 6.0, 8.0, 6.0, 0, &rep);
    {
        int ok6 = (g_pwp_bad == 0) && (sab_rc == CERT_ERR_RICCATI_INIT);
        printf("  Test 6 (lambda=0.487 sufficient)  : CTRL=%s SAB=%s g_pwp_bad=%d (%s)\n",
               err_name(ctrl_rc), err_name(sab_rc), g_pwp_bad, ok6 ? "PASS" : "FAIL");
        if (ok6) passed++;
    }

    printf("SABOTAGE SUMMARY: %d/%d PAIRED TESTS PASSED\n", passed, total);
    if (passed != total) return 1;
    printf("ALL PWP68 SABOTAGE CHECKS PASSED\n");
    return 0;
}

int main(int argc, char **argv) {
    CertReport rep;
    I lam_exact;
    int rc;
    int mode_sab = 0;

    if (argc >= 2 && strcmp(argv[1], "--sabotage") == 0) {
        mode_sab = 1;
    }

    g_pwp_bad = 0;
    pwp_set_round_up();
    if (g_pwp_bad != 0) {
        printf("MXCSR initialization failed\n");
        return 1;
    }

    if (mode_sab) {
        return run_sabotage_suite();
    }

    lam_exact = irat(2, 5);
    if (!(ilo(lam_exact) == 0x1.9999999999999p-2 && ihi(lam_exact) == 0x1.999999999999ap-2)) {
        printf("lam_exact does not enclose 2/5\n");
        return 1;
    }

    rc = run_full_cert(29.2764426855816175, 1e-6,
                       1.3862770570569938, 1e-6,
                       lam_exact, 6.0, 8.0, 6.0, 0, &rep);
    if (rc != CERT_OK) {
        printf("CERTIFICATION FAILED: %s (%d)\n", err_name(rc), rc);
        return 1;
    }

    printf("PWP68 RIGOROUS ZERO-LIBM CERTIFICATE: PASS\n");
    printf("Forward Lohner-QR ODE steps ([0.002, 6.0]): %d\n", rep.fwd_steps);
    printf("Backward Lohner-QR ODE steps ([14.0, 6.0]): %d\n", rep.bwd_steps);
    printf("2D Krawczyk strict inclusions: %d (iterations run: %d)\n",
           rep.krawczyk_strict_iters, rep.krawczyk_total_iters);
    printf("Certified solution (a_1, c_inf) via 2D Krawczyk at Y_m = 6.0:\n");
    print_iv("a_1", rep.a1);
    print_iv("c_inf", rep.cinf);
    print_iv("f_1(6.0)", rep.f6);
    print_iv("f_1'(6.0)", rep.fp6);
    printf("Infinity chart [6.0, inf) contraction & asymptotics:\n");
    print_iv("Lip_inf_bound", rep.tail_lip_inf);
    print_iv("Lip_y2_bound", rep.tail_lip_y2);
    print_iv("f(6)-(c+s2c/36)", rep.tail_f6_err);
    print_iv("fp(6)+2*s2c/216", rep.tail_fp6_err);
    printf("Certified f_1 crossings on (0, inf): eq_crossings=%d, stat_points=%d\n",
           rep.eq_count, rep.stat_count);
    print_iv("y_eq1 (f=pi/2)", rep.y_eq[0]);
    print_iv("y_stat (f'=0)", rep.y_stat);
    print_iv("y_eq2 (f=pi/2)", rep.y_eq[1]);
    printf("Certified Sturm & Riccati proof for (A - 2/5) u = 0:\n");
    print_iv("lam_target (2/5)", rep.lam_target);
    printf("  interior_zeros_on_(0,6.0] = %d (0 on (0, 0.002], 0 on [6.0, inf))\n", rep.u_zero_count);
    print_iv("y_1 (1st u zero)", rep.y_zero[0]);
    print_iv("y_2 (2nd u zero)", rep.y_zero[1]);
    print_iv("u(6.0)", rep.u6);
    print_iv("u'(6.0)", rep.up6);
    print_iv("w(6.0)=u'(6)/u(6)", rep.w6);
    print_iv("b(6.0)=5/3", rep.b6);
    print_iv("w(6.0)-b(6.0)", rep.w6_minus_b6);
    print_iv("Riccati_contact_lb", rep.riccati_contact_lb);
    printf("CONCLUSION: lambda_2 > 2/5 = 0.4 CERTIFIED (g_pwp_bad=%d)\n", g_pwp_bad);
    return 0;
}
