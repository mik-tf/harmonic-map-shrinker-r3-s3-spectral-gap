---
title: "How an excited geometric blowup clears every hidden zero mode: the first excited harmonic-map shrinker"
description: "A plain-language introduction to our certified local uniqueness proof and strict spectral gap lambda_2 > 0.4 for the first excited corotational harmonic-map heat-flow shrinker from R^3 to S^3: why its gauge mode changes sign, how a two-ended matching and Riccati barrier tame the infinite half-line, and how C99 interval arithmetic, mpmath, and Lean 4 certify the gap."
author: "Michaël Perreault"
date: "2026-12-28"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
header_title: "How an excited geometric blowup clears zero modes"
---

**Abstract.** When a smooth map from three-dimensional space into a three-dimensional sphere evolves by harmonic-map heat flow, it can pinch into a point singularity in finite time by zooming into a self-similar profile called a *shrinker*. Alongside the simple monotone ground shrinker, the equations support an excited profile that launches steeply from the origin, overshoots the sphere's equator twice, and settles toward a limiting angle near $1.38628$. Because this excited profile already has two known instabilities, ruling out any extra hidden zero modes or unstable directions above the time-shift eigenvalue $-1$ defeats the standard positivity argument used for the ground state. This plain-language introduction explains how matching a rigorous origin power series and Lohner-QR interval integrator against an exact Banach contraction chart at infinity isolates the excited shrinker uniquely in a tiny neighborhood, and how an explicit Riccati barrier on the infinite tail proves that its third eigenvalue sits strictly above $0.4$ (far clear of zero). It accompanies the research paper *Certified Local Identification and Spectral Gap Above 0.4 for the First Excited Corotational Harmonic-Map Shrinker into the 3-Sphere*.

**Keywords.** harmonic map heat flow; self-similar shrinker; spectral gap; Sturm oscillation; Riccati barrier; interval arithmetic; Lean 4.

**MSC 2020.** 35K58 (primary); 35B40, 35P15, 58E20, 65G40 (secondary).

*Version 1.0.1, 2026-12-28. DOI: [10.5281/zenodo.25729836](https://doi.org/10.5281/zenodo.25729836). This text is licensed under CC BY 4.0.*

# Wrapping a sphere until a singularity forms {#sec.wrapping}

Imagine stretching an elastic membrane across three-dimensional space $\mathbb{R}^3$ and wrapping it onto a three-dimensional sphere $S^3$, then letting the tension relax by heat diffusion. In critical dimensions $3 \le d \le 6$, the harmonic-map heat flow does not always relax smoothly: energy can concentrate at a point and blow up in finite time $T$, looking ever closer to a *self-similar shrinker* $U(x, t) = f(|x| / \sqrt{T - t})$. Because the map is corotational, its entire shape is captured by a single angle function $f(y)$ measuring how far from the north pole the map wraps at rescaled radius $y = |x| / \sqrt{T - t}$.

In 1999, Huijun Fan showed that shooting from the origin with different initial slopes $f'(0) = a$ produces a whole ladder of smooth shrinkers indexed by how many times $f(y)$ crosses the sphere's equator $\pi/2$ [Fan99]. The simplest solution, the *ground shrinker* $f_0$, starts gently near $a_0 \approx 2.73875$, crosses the equator once, and climbs monotonically toward its limit [BB11; BD18]. Turn the initial kick up roughly tenfold to $a_1 \approx 29.27644$, and a richer profile emerges: the first excited shrinker $f_1$ surges past the equator $\pi/2$ around $y_{\mathrm{eq},1} \approx 0.0893$, reaches a peak above $\pi/2$ at $y_{\mathrm{stat}} \approx 0.2263$, turns downward through a second equator crossing at $y_{\mathrm{eq},2} \approx 0.9421$, and glides asymptotically to a constant angle $c_\infty \approx 1.386277$ (Figure 1).

![First excited corotational shrinker profile and its gauge eigenmode on the positive half-line. Left: the angle profile starting at slope 29.27644, crossing the equator twice around its stationary peak near 0.2263, and approaching the asymptotic angle 1.386277 past radius 6. Right: the time-shift gauge mode crossing zero once at the stationary peak, proving the Morse index is at least two.](../figures/fig1_shrinker_profile.png){width=90%}

<!-- audio-description
Two-panel figure showing the first excited corotational shrinker f_1(y) and its gauge mode g(y) = y f_1'(y). Panel (a) displays f_1 rising steeply to a peak above pi/2 at y_stat near 0.2263, crossing pi/2 at y_eq1 near 0.0893 and y_eq2 near 0.9421 (with a magnified origin inset), and decaying smoothly toward c_inf near 1.386277 past Y_m = 6. Panel (b) shows g(y) crossing zero once at y_stat, proving at least one eigenvalue lies below -1.
-->

That single dip past the equator and turn back downward is precisely what creates a puzzle for stability analysis.

# Why the excited shrinker defeats the ground-state proof {#sec.gap}

To understand how perturbations evolve around $f_1$, one studies the eigenvalues $\lambda_0 < \lambda_1 < \lambda_2 < \cdots$ of the linearized operator $A$ in a Gaussian-weighted space. Time-shift symmetry of the blowup time $T$ always produces an exact eigenvalue $\lambda = -1$ with eigenfunction $g(y) = y f_1'(y)$. Because $f_1$ rises and then falls, $g(y)$ crosses zero exactly once at the peak $y_{\mathrm{stat}}$, which by Sturm oscillation theory forces $\lambda = -1$ to be the second eigenvalue $\lambda_1 = -1$ (so $\lambda_0 < -1$ is already one stronger instability, numerically near $-53.30$ [BB11]).

For the monotone ground shrinker $f_0$, $f_0'(y) > 0$ everywhere, so its gauge mode has no zeros and is automatically the ground state ($\lambda_0 = -1$), which immediately places $\lambda_1 > -1$; Biernat and Donninger [BD18, Section 3] then count zeros at zero energy to prove $\lambda_1 > 0$ [BD18; BDS17]. For $f_1$, that positivity shortcut collapses: knowing $\lambda_1 = -1$ leaves the entire region $(-1, 0]$ wide open. Could a hidden negative eigenvalue or a neutral zero mode ($\lambda_2 = 0$) lurk between $-1$ and $0$, destabilizing finite-codimension blowup constructions [AKS26]? Numerical shooting in [BB11] placed $\lambda_2$ near $0.48625$, yet no finite-box numerical run can rule out a zero mode or prove local uniqueness of $f_1$ on the unbounded half-line $(0, \infty)$.

# Taming both ends of the infinite half-line {#sec.twoends}

Our proof combines a two-ended shooting contraction for $f_1$ with an elementary barrier for the third eigenvalue $\lambda_2$:

1. **Exact contraction at infinity.** Rewriting $f_1(y) = c_\infty + \eta(y)$ turns the tail equation on $[6, \infty)$ into an integral fixed-point operator $T_{c_\infty}$ whose contraction rate is at most $1/18 < 1$. This immediately explains why a $1/y$ decay or $c_\infty = \pi/2$ is impossible and encloses the tail rigorously from radius $14$ back to $Y_m = 6$.
2. **2D Krawczyk uniqueness at the matching point.** Propagating a degree-51 origin power series ($26$ odd terms, truncation order $M = 52$) with analytic majorant bounds from $0$ to $0.002$ and $362$ steps of degree-18 Lohner interval integration from $0.002$ to $6$, we match forward and backward branches ($161$ backward steps from $14$ to $6$) at $Y_m = 6$ using a 2D interval Krawczyk box. This proves existence and local uniqueness of $(a_1, c_\infty)$ within radius $\le 5.22 \times 10^{-11}$, alongside the exact count of two equator crossings and one stationary point inside that box.
3. **Sturm zeros and a Riccati barrier above $0.4$.** Enclosing the test energy $\lambda = 2/5 = 0.4$ tightly in an exact binary64 bracket, we integrate the regular mode $u(y)$ across $[0, 6]$ and certify exactly two interior zeros ($y_1 \approx 0.2248$ and $y_2 \approx 1.7831$) with $u(6) > 0$ and logarithmic derivative $w(6) = u'(6)/u(6) > 1.7504 > 5/3$. On $[6, \infty)$, the explicit barrier $b(y) = y/2 - 8/y$ satisfies $w' - b' \ge 22/45 > 0$ at any hypothetical crossing $w = b$ regardless of $f_1(y)$ (using only $\cos(2 f_1) \ge -1$). Thus $w(y) > b(y)$ for all $y \ge 6$: $u$ never vanishes again and grows too fast to be square-integrable, proving $\lambda_2 > 0.4$ strictly (Figure 2).

Figure 2 contrasts this certified threshold behavior at $\lambda = 0.4$ against a nearby sabotage test energy $\lambda = 0.50$ (whose status as an eigenvalue is unproved).

![Sturm oscillation count and Riccati tail barrier comparing the certified threshold against a sabotage test energy. Left: the regular mode at spectral parameter 0.4 crosses zero twice and stays positive past radius 6, whereas at 0.50 a third zero appears near 6.359. Right: the Riccati ratio at 0.4 remains strictly above the green subsolution barrier across the entire tail past radius 6, whereas at 0.50 it plunges below the barrier and blows down at the third zero.](../figures/fig2_sturm_riccati_gap.png){width=90%}

<!-- audio-description
Two-panel comparison of the Sturm mode and Riccati ratio at lambda = 0.4 and lambda = 0.50. Panel (a) shows the blue lambda = 0.4 solution with two zeros y_1, y_2 and positive growth past Y_* = 6, while the dashed vermilion lambda = 0.50 curve crosses zero a third time near 6.359. Panel (b) shows w(y) at lambda = 0.4 staying strictly above the green barrier b(y) = y/2 - 8/y for all y >= 6, while the dashed vermilion lambda = 0.50 curve falls below b(y) and diverges downward.
-->

In this way, two simple inequalities at $y = 6$ and beyond seal off the infinite tail completely.

# Three independent pillars of verification {#sec.pillars}

Every finite-domain bound is proved by a standalone strict-C99 directed-rounding interval program (`cert_shrinker_s3.c`) with zero `libm` calls, audited at the assembly level for zero FMA, hardware square-root, or x87 instructions, verified byte-identically across `-O0`, `-O2`, and UBSan+ASan builds, and tested against six sabotage perturbations sharing a verified baseline (including $\lambda = 0.50$ certifying $3$ zeros on $[0, 6.8]$ and $\lambda = 0.487$ rejecting the sufficient Riccati condition) [Moo66; Loh87; Tuc11]. An independent $40$-digit working-precision `mpmath` cross-check (`check_mpmath.py`) confirms all $15$ quantities strictly inside the C99 hexadecimal intervals with matching residual $1.88 \times 10^{-29}$, `check_outward_decimals.py` verifies zero inward decimal endpoints, and a zero-dependency Lean 4.36.0 project audits all $46$ public theorems (`36` axiom-free, `10` `propext`-only, `0 sorry`, `0 native_decide`, `leanchecker` exit `0`), leaving the classical continuum Sturm-Liouville and ODE existence bridges proved analytically in the research paper.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read-paper .unnumbered}

This introduction accompanies the research paper *Certified Local Identification and Spectral Gap Above 0.4 for the First Excited Corotational Harmonic-Map Shrinker into the 3-Sphere* by Michaël Perreault (version 1.0, December 2026), which contains all formal proofs, exact hexadecimal tables, the zero-`libm` C99 certifier, the `mpmath` cross-check, the Lean 4.36.0 library, and the verification archive (target public repository: https://github.com/mik-tf/harmonic-map-shrinker-r3-s3-spectral-gap).

# References {#sec.refs .unnumbered}

- **[AKS26]** J. Angerer, S. Kistner, B. Schörkhuber, *Existence of a stable shrinker for the corotational harmonic map heat flow in higher space dimensions*, arXiv:2607.27072 (2026).
- **[BB11]** P. Biernat, P. Bizoń, *Shrinkers, expanders, and the unique continuation beyond generic blowup in the heat flow for harmonic maps between spheres*, Nonlinearity **24** (2011), no. 8, 2211-2228, doi:10.1088/0951-7715/24/8/005, arXiv:1101.0713.
- **[BD18]** P. Biernat, R. Donninger, *Construction of a spectrally stable self-similar blowup solution to the supercritical corotational harmonic map heat flow*, Nonlinearity **31** (2018), no. 8, 3543-3566, doi:10.1088/1361-6544/aabe4c, arXiv:1610.09496.
- **[BDS17]** P. Biernat, R. Donninger, B. Schörkhuber, *Stable self-similar blowup in the supercritical heat flow of harmonic maps*, Calc. Var. Partial Differential Equations **56** (2017), no. 6, doi:10.1007/s00526-017-1256-z, arXiv:1610.09497.
- **[Fan99]** H. Fan, *Existence of the self-similar solutions in the heat flow of harmonic maps*, Sci. China Ser. A **42** (1999), no. 2, 113-132, doi:10.1007/BF02876563.
- **[Loh87]** R. J. Lohner, *Enclosing the solutions of ordinary initial and boundary value problems*, in *Computerarithmetic: Scientific Computation and Programming Languages* (E. Kaucher, U. Kulisch, C. Ullrich, eds.), Teubner, Stuttgart, 1987, pp. 255-286.
- **[Moo66]** R. E. Moore, *Interval Analysis*, Prentice-Hall, Englewood Cliffs, NJ, 1966.
- **[Tuc11]** W. Tucker, *Validated Numerics: A Short Introduction to Rigorous Computations*, Princeton University Press, Princeton, NJ, 2011.
