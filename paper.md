---
title: "Certified Local Identification and Spectral Gap Above 0.4 for the First Excited Corotational Harmonic-Map Shrinker into the 3-Sphere"
description: "We prove local existence, uniqueness, profile topology, and the strict spectral gap lambda_2 > 2/5 = 0.4 for the linearized operator around the first excited corotational harmonic-map heat-flow shrinker f_1 from R^3 to S^3, enclosing a_1 near 29.2764426856 and c_inf near 1.3862770571 and ruling out neutral or unstable modes in (-1, 0.4]."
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
header_title: "First excited harmonic-map shrinker spectral gap"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We give a computer-assisted proof of local existence, uniqueness, crossing topology, and a strict third-eigenvalue spectral gap $\lambda_2 > 2/5 = 0.4$ for the linearized self-adjoint operator $A$ around the first excited corotational harmonic-map shrinker $f_1 : (0, \infty) \to \mathbb{R}$ from $\mathbb{R}^3$ to $S^3$. Matching a degree-51 origin Taylor majorant chart ($26$ odd terms, $M = 52$) on $[0, 0.002]$ and $362$ degree-18 Lohner-QR steps on $[0.002, 6]$ against a Banach contraction infinity chart on $[6, \infty)$ ($\mathrm{Lip}_\infty \le 1/18$) and $161$ backward steps from $14$ via a 2D Krawczyk operator at $Y_m = 6$, we isolate $(a_1, c_\infty) = (f_1'(0), \lim_{y\to\infty} f_1(y))$ inside $a_1 \in [29.276442685536935,\, 29.276442685626229]$ and $c_\infty \in [1.3862770570048696,\, 1.3862770571091157]$, with two transverse equator crossings $\pi/2$ and one stationary point (so $g(y) = y f_1'(y)$ is the second eigenfunction, $\lambda_1 = -1$). For $(A - 2/5)u = 0$ ($2/5 \in [0\mathrm{x}1.9999999999999\mathrm{p}{-2},\, 0\mathrm{x}1.999999999999\mathrm{a}\mathrm{p}{-2}]$), we certify $u > 0$ on $(0, 0.002]$, two simple zeros $y_1, y_2$ on $(0, 6]$, and $w(6) = u'(6)/u(6) > 5/3$ with Riccati barrier $b(y) = y/2 - 8/y$ on $[6, \infty)$ satisfying $w' - b' \ge 22/45 > 0$ at $w = b$. Thus $u > 0$ on $[6, \infty)$ and $u \notin L^2((0, \infty), y^2 e^{-y^2/4} dy)$, excluding $(-1, 0.4]$ and giving $\lambda_2 > 0.4$. Verification uses analytic bridges, a zero-`libm` C99 MXCSR certifier (no FMA/hwsqrt/x87, `-O0 == -O2 == UBSan+ASan`, $6/6$ sabotage rejections), 40-digit `mpmath` ($15/15$), outward-decimal checks ($0$ inward), and Lean 4.36.0 ($46$ declarations, $0$ `sorry`: $36$ axiom-free, $10$ `propext`-only).

**Keywords.** harmonic map heat flow, self-similar shrinker, corotational equivariance, spectral gap, Morse index, Sturm oscillation, Riccati barrier, Krawczyk operator, interval arithmetic, Lean 4.

**MSC 2020.** 35K58 (primary); 35B40, 35P15, 58E20, 65G40 (secondary).

*Version 1.0.1, 2026-12-28. DOI: [10.5281/zenodo.25729836](https://doi.org/10.5281/zenodo.25729836). Research paper. The text and figures are licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

```{=latex}
\newtheorem{proposition}[theorem]{Proposition}
\theoremstyle{remark}
\newtheorem{remark}{Remark}
```

# Introduction {#sec.intro}

## Background and prior work {#sec.background}

Self-similar shrinkers of the corotational harmonic-map heat flow from $\mathbb{R}^d$ into the unit $d$-sphere $S^d$ ($3 \le d \le 6$) play a central role in Type I blowup dynamics. Substituting the similarity ansatz $U(x, t) = f(|x| / \sqrt{T - t})$ into the harmonic-map heat flow on $\mathbb{R}^3 \to S^3$ ($d = 3$) reduces the parabolic PDE to the singular second-order ODE on $y \in (0, \infty)$:
$$f''(y) + \left(\frac{2}{y} - \frac{y}{2}\right) f'(y) - \frac{\sin(2 f(y))}{y^2} = 0, \qquad f(0) = 0, \qquad f'(0) = a. \tag{1}$$
Linearizing the rescaled flow around a regular shrinker $f$ in the Gaussian-weighted Hilbert space $L^2((0, \infty), \rho(y)\,dy)$ with weight $\rho(y) := y^2 e^{-y^2/4}$ yields the symmetric Sturm-Liouville operator
$$A u := -u'' - \left(\frac{2}{y} - \frac{y}{2}\right) u' + \frac{2 \cos(2 f(y))}{y^2}\,u. \tag{2}$$
Under the unitary Liouville transformation $\psi(y) := y e^{-y^2/8} u(y)$, $A$ is unitarily equivalent to the one-dimensional Schrödinger operator $H = -d^2/dy^2 + V_{\mathrm{eff}}(y)$ on $L^2((0, \infty), dy)$ with effective potential
$$V_{\mathrm{eff}}(y) = \frac{y^2}{16} - \frac{3}{4} + \frac{2 \cos(2 f(y))}{y^2}. \tag{3}$$
Since $f(y) = O(y)$ near $y = 0$, $V_{\mathrm{eff}}(y) = 2/y^2 + O(1)$ exhibits an $\ell = 1$ limit-point centrifugal barrier at $y = 0$, while $V_{\mathrm{eff}}(y) \sim y^2/16 \to +\infty$ as $y \to \infty$ places $y = \infty$ in the limit-point case as well. Thus $A$ is essentially self-adjoint on $C_c^\infty((0, \infty))$ with compact resolvent and purely discrete, simple eigenvalues $\lambda_0 < \lambda_1 < \lambda_2 < \cdots \to +\infty$. Moreover, for any non-constant regular shrinker $f$ ($a = f'(0) \ne 0$), differentiating the rescaled profile identity $y \mapsto f(\kappa y)$ at $\kappa = 1$ confirms that $g(y) := y f'(y) \not\equiv 0$ solves $(A + 1)g = 0$; when $f$ is bounded at infinity, integrability of $(y^2 e^{-y^2/4} f')' = e^{-y^2/4}\sin(2f)$ forces $\lim_{y\to\infty} y^2 e^{-y^2/4} f'(y) = 0$ and hence $g(y) = O(y^{-2}) \in L^2((0,\infty), \rho\,dy)$, making $g$ an eigenfunction at $\lambda = -1$ (reflecting time-shift symmetry of $T - t$).

In the literature on corotational harmonic-map shrinkers, several foundational components are already established:

1. **Qualitative existence of the shooting family.** Fan [Fan99] established the qualitative existence of global regular self-similar shrinker solutions in space dimensions $3 \le d \le 6$ via shooting from $y = 0$, producing an infinite family indexed by the number of equator crossings $f = \pi/2$ (as credited in [BB11; AKS26]; we rely on that attribution without checking [Fan99] directly). That qualitative existence argument neither pins down an explicit shooting-slope interval nor establishes local uniqueness around a specific excited slope.
2. **Numerical identification and low-spectrum count for $f_1$.** Biernat and Bizoń [BB11] computed the ground shrinker $f_0$ ($n = 1$ crossing, $f_0'(0) \approx 2.738753$) and the first excited shrinker $f_1$ ($n = 2$ crossings, $a_1 = f_1'(0) \approx 29.27644$) numerically in Tables I and II (crediting Fan's indexed family), reporting approximate eigenvalues $\lambda_0 \approx -53.2995$, $\lambda_1 = -1$, and $\lambda_2 \approx 0.48625$ for $f_1$. In their discussion surrounding equations (47)-(48), they observed that the gauge mode $y f_1'$ has $n - 1 = 1$ interior zero and therefore identifies $\lambda_1 = -1$ as the exact second eigenvalue by Sturm oscillation (giving $\lambda_0 < \lambda_1 = -1$), while explicitly flagging the exclusion of further negative or neutral eigenvalues above $-1$ as numerical.
3. **Ground-state spectral and nonlinear stability for $f_0$.** Biernat and Donninger [BD18] rigorously constructed the monotone ground shrinker $f_0$ ($n = 1$) and proved its mode stability: while gauge positivity $y f_0'(y) > 0$ identifies $\lambda_0 = -1$ (and cannot by itself rule out $(-1, 0]$), [BD18, Section 3] separately counts zeros at zero energy to exclude all eigenvalues in $(-1, 0]$; Biernat, Donninger, and Schörkhuber [BDS17] proved nonlinear stability of $f_0$. Because $y f_1'(y)$ changes sign once, neither the $f_0$ positivity argument nor the ground-state zero-energy count applies directly to $f_1$ ($n = 2$).
4. **General finite-codimension shrinker stability.** Angerer, Kistner, and Schörkhuber [AKS26, Theorems 1.1 and 2.4] constructed the stable ground shrinker profile and established general finite-codimension conditional stability for shrinkers in dimensions $3 \le d \le 6$, leaving explicit excited-profile localization and quantitative excited spectral gaps open. (Related mode-stability results for hyperbolic wave maps [CDG16] and higher-dimensional or perturbed-target heat-flow shrinkers [GKS24; Wit26] address different equations or ground profiles.)

To position our contribution accurately: the qualitative shooting family [Fan99], the numerical discovery of $f_1$ near $a_1 \approx 29.27644$ and its eigenvalue $\lambda_2 \approx 0.48625$ [BB11], the identification of $\lambda_1 = -1$ via the single interior zero of $y f_1'$ [BB11], and the rigorous theory of the ground shrinker $f_0$ and general finite-codimension stability [BD18; BDS17; AKS26] are all prior work. Our novelty is strictly limited to a rigorous computer-assisted proof establishing (i) explicit certified local identification and uniqueness of $f_1$ in a tight neighborhood of $(a_1, c_\infty)$ (certifying the two-crossing, single-peak topology within that box), and (ii) the quantitative excited spectral gap $\lambda_2 > 2/5 = 0.4$ strictly (excluding all eigenvalues in $(-1, 0.4]$).

## Main result {#sec.main-result}

All numerical enclosures stated below are outward-rounded decimal representations of the lossless IEEE-754 binary64 hexadecimal (`%a`) intervals produced by our standalone zero-`libm` C99 certifier (`results/cert_O2.txt`).

```{=latex}
\begin{theorem}[Certified local identification, profile topology, and spectral gap $\lambda_2 > 0.4$]\label{thm:main}
```

Consider the corotational harmonic-map heat-flow shrinker ODE (1) from $\mathbb{R}^3$ to $S^3$ and the linearized operator $A$ in (2) on $L^2((0, \infty), \rho(y)\,dy)$ with $\rho(y) = y^2 e^{-y^2/4}$.

1. **Infinity contraction chart at $Y_m = 6$.** On the Banach space $C_b([6, \infty))$ equipped with the supremum norm, the exact tail fixed-point operator
   $$(T_{c_\infty}\eta)(y) := \int_y^\infty \frac{e^{t^2/4}}{t^2} \left(\int_t^\infty e^{-s^2/4} \sin\bigl(2 c_\infty + 2\eta(s)\bigr)\,ds\right) dt \tag{4}$$
   is a strict contraction with certified Lipschitz upper bound $\mathrm{Lip}_\infty \le 2/36 = 1/18 < 1$ (and $\mathrm{Lip}_{y^2} \le 1/36 < 1$ on the finite weighted-norm space $C_{y^2}([6, \infty))$). For every $c_\infty \in \mathbb{R}$, $T_{c_\infty}$ admits a unique bounded fixed point $\eta_*$ defining the unique asymptotically constant tail branch $f_+(y; c_\infty) = c_\infty + \eta_*(y)$ on $[6, \infty)$.
2. **Explicit local existence, uniqueness, and profile topology of $f_1$.** Via 2D interval Krawczyk certification of the matching map $F(a, c) = \bigl(f_-(6; a) - f_+(6; c),\, f_-'(6; a) - f_+'(6; c)\bigr)$ at $Y_m = 6$ ($\mathrm{cond}_2(DF) \approx 1.823$), there exists a unique regular two-crossing shrinker pair $(a_1, c_\infty)$ in the certified neighborhood box, with outward-rounded enclosures (Table 2 gives exact IEEE-754 hex bounds)
   $$\begin{aligned}
   a_1 &\in [29.276442685536935,\, 29.276442685626229], \\
   c_\infty &\in [1.3862770570048696,\, 1.3862770571091157], \\
   f_1(6) &\in [1.395815882167807,\, 1.3958158822691032], \\
   f_1'(6) &\in [-0.0030351281344606577,\, -0.0030351281327768522].
   \end{aligned}$$
   On $[6, \infty)$, $f_1(y) \in (0, \pi/2)$ and $f_1'(y) < 0$ strictly. On $(0, \infty)$, $f_1$ has exactly $2$ simple equator crossings ($f_1 = \pi/2$) and exactly $1$ simple interior stationary point ($f_1' = 0$):
   $$\begin{aligned}
   y_{\mathrm{eq},1} &\in [0.089305046460750395,\, 0.089305046462358693], \\
   y_{\mathrm{stat}} &\in [0.22628094645759308,\, 0.22628094647408312], \\
   y_{\mathrm{eq},2} &\in [0.94207633093435005,\, 0.94207633112061462].
   \end{aligned}$$
   In particular, the gauge eigenmode $g(y) = y f_1'(y) \not\equiv 0$ solves $A g = -g$ with exactly $1$ interior zero $y_{\mathrm{stat}}$, certifying that $\lambda_1 = -1$ is the exact second eigenvalue of $A$ (Morse index $\ge 2$).
3. **Exact Sturm zero count on $(0, 6]$ at $\lambda = 2/5 = 0.4$.** Let $u(y)$ be the regular solution of $(A - 2/5)u = 0$ normalized by $u(y) = y + O(y^3)$ as $y \to 0^+$, propagated with $2/5$ strictly enclosed in $[0\mathrm{x}1.9999999999999\mathrm{p}{-2},\, 0\mathrm{x}1.999999999999\mathrm{a}\mathrm{p}{-2}]$. Then $u(y) \ge (14/15) y > 0$ on $(0, 0.002]$, and $u$ has **exactly $2$** simple interior zeros on $(0, 6]$:
   $$\begin{aligned}
   y_1 &\in [0.22475177106026192,\, 0.22475177109324196], \\
   y_2 &\in [1.7830642785175527,\, 1.7830642787038174].
   \end{aligned}$$
   At $Y_* = 6$,
   $$\begin{aligned}
   u(6) &\in [0.090875053148502388,\, 0.090875053255965996] > 0, \\
   w(6) := \frac{u'(6)}{u(6)} &\in [1.7504012086630091,\, 1.7504012128527083],
   \end{aligned}$$
   exceeding the explicit barrier endpoint $b(6) = 5/3$ by $w(6) - 5/3 \in [0.083734541996342448,\, 0.083734546186041703] > 0$.
4. **Riccati tail barrier on $[6, \infty)$ and strict spectral gap $\lambda_2 > 0.4$.** With the subsolution barrier $b(y) := y/2 - 8/y$, for all $y \ge 6$ and any real $f_1(y)$ ($\cos(2 f_1(y)) \ge -1$), at any hypothetical crossing $w(y) = b(y)$ the Riccati ODE satisfies
   $$w'(y) - b'(y) \ge \frac{8 - 3}{2} - \frac{2}{5} - \frac{64 - 8 + 2}{y^2} = \frac{21}{10} - \frac{58}{y^2} \ge \frac{21}{10} - \frac{58}{36} = \frac{22}{45} > 0.$$
   Hence $w(y) > b(y) \ge 5/3 > 0$ for all $y \ge 6$, which implies $u(y) > 0$ for all $y \ge 6$ (so $(A - 2/5)u = 0$ has exactly $2$ interior zeros on $(0, \infty)$, forcing $\lambda_2 \ge 0.4$) and $u(y) \ge u(6) (6/y)^8 e^{(y^2 - 36)/4}$ for all $y \ge 6$ (so $u \notin L^2((0, \infty), \rho\,dy)$, ruling out $\lambda_2 = 0.4$). Therefore
   $$\lambda_0 < \lambda_1 = -1 < 0 < \frac{2}{5} = 0.4 < \lambda_2.$$

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.main
label: PROVED
certificate: results/cert_O2.txt
-->

\begin{remark}[Non-certified reference eigenvalue]\label{rem:lam2-ref}
Starting from supplied high-precision candidate constants, an independent `mpmath` shooting run at $40$-digit working precision (`odefun` tolerance $10^{-32}$, checked against matching and Wronskian residual gates) places the third eigenvalue near $\lambda_2 \approx 0.486252294063604103163110089185$ (consistent with [BB11, Table II]). In our paired sabotage suite, $\lambda = 0.50$ certifies three interior zeros on $[0, 6.8]$ (witnessing $\lambda_2 < 0.50$), whereas rejection of the sufficient Riccati condition $w(6) > b(6)$ at $\lambda = 0.487$ alone does not prove an upper bound on $\lambda_2$. Only the certified lower bound $\lambda_2 > 0.4$ in Theorem \ref{thm:main} is claimed as proved.
\end{remark}

Figure 1 displays the certified profile $f_1(y)$ with its two equator crossings, single stationary peak, and asymptotic approach to $c_\infty$, together with the single-zero gauge eigenmode $g(y) = y f_1'(y)$ confirming $\lambda_1 = -1$ as the second eigenvalue.

![First excited corotational shrinker profile and gauge eigenmode on $(0, \infty)$. Left: certified shrinker angle $f_1(y)$ starting with slope $a_1 \approx 29.27644$, crossing the equator $\pi/2$ at $y_{\mathrm{eq},1} \approx 0.0893$ and $y_{\mathrm{eq},2} \approx 0.9421$ around the stationary peak $y_{\mathrm{stat}} \approx 0.2263$ (magnified in the inset) and approaching $c_\infty \approx 1.386277$. Right: time-scaling gauge eigenmode $g(y) = y f_1'(y)$ ($\lambda_1 = -1$) exhibiting its unique interior zero at $y_{\mathrm{stat}}$ and rapid decay past the Krawczyk matching radius $Y_m = 6$.](figures/fig1_shrinker_profile.pdf){width=98%}

<!-- audio-description
Two-panel figure of the first excited corotational shrinker profile f_1(y) and its gauge eigenmode g(y). Panel (a) shows f_1(y) rising steeply from 0 to a peak above pi/2 at y_stat near 0.2263, crossing pi/2 at y_eq1 near 0.0893 and y_eq2 near 0.9421 (highlighted in an inset for y <= 0.42), and decreasing toward c_inf near 1.386277 past Y_m = 6. Panel (b) plots g(y) = y f_1'(y) with a single interior zero at y_stat, positive orange-shaded lobe before y_stat and negative blue-shaded tail beyond y_stat, establishing Morse index at least 2.
-->

The remainder of the paper is organized as follows. Section \ref{sec.origin} constructs the regular origin Taylor chart on $[0, 0.002]$ ($26$ odd terms through degree $51$, truncation order $M = 52$) and proves origin uniqueness and the finite-to-infinite majorant bounds (`Proposition 2`). Section \ref{sec.infinity} proves the infinity contraction chart (`Proposition 3`), the asymptotic Lagrange remainder and sensitivity bounds at $Y_{\mathrm{tail}} = 14$, and the 2D Krawczyk uniqueness theorem at $Y_m = 6$ (`Proposition 4`). Section \ref{sec.sturm} details the degree-18 Lohner-QR propagation over $362$ forward steps, the profile root enclosures, and the Sturm zero count on $(0, 6]$ (`Proposition 5`). Section \ref{sec.riccati} proves the Riccati tail barrier on $[6, \infty)$, the non-$L^2$ growth bound, and the strict inequality $\lambda_2 > 0.4$ (`Proposition 6`). Section \ref{sec.results} tabulates all $15$ certified hexadecimal and outward-rounded decimal enclosures alongside the $40$-digit `mpmath` cross-check, and Section \ref{sec.verification} documents the zero-`libm` C99 binary audits, $6/6$ sabotage controls, outward-decimal containment check, and $46$-declaration Lean 4.36.0 structural formalization.

# Singularity-free origin chart and analytic majorant {#sec.origin}

## Self-adjoint setting and odd Taylor recurrences {#sec.origin-rec}

Multiplying (1) by $y^2$ gives the polynomial-coefficient ODE
$$y^2 f'' + \left(2y - \frac{y^3}{2}\right) f' - \sin(2f) = 0, \qquad f(0) = 0, \quad f'(0) = a_1. \tag{5}$$
For the spectral problem $(A - \lambda)u = 0$ with $u(0) = 0$ and $u'(0) = 1$, multiplying by $y^2$ likewise gives
$$y^2 u'' + \left(2y - \frac{y^3}{2}\right) u' + \bigl(\lambda y^2 - 2\cos(2f(y))\bigr) u = 0. \tag{6}$$
Similarly, the variational sensitivity $v(y) := \partial_{a_1} f(y; a_1)$ satisfies (6) at $\lambda = 0$ with initial normalization $v(0) = 0$, $v'(0) = 1$.

To verify that $A$ is self-adjoint with purely discrete simple spectrum $\lambda_0 < \lambda_1 < \lambda_2 < \cdots$, conjugate by the unitary map $U : L^2((0, \infty), \rho\,dy) \to L^2((0, \infty), dy)$, $(Uu)(y) = y e^{-y^2/8} u(y)$. A direct differentiation confirms $U A U^{-1} = H = -d^2/dy^2 + V_{\mathrm{eff}}(y)$ with $V_{\mathrm{eff}}$ in (3). Because $f(y) = a_1 y + O(y^3)$ near $y = 0$, $\cos(2f(y)) = 1 + O(y^2)$ implies $V_{\mathrm{eff}}(y) = 2/y^2 + O(1)$ as $y \to 0^+$. By Weyl's limit-point criterion (since $2 \ge 3/4$), $H$ is limit-point at $y = 0$, and the Frobenius indices of $(H - \lambda)\psi = 0$ at $y = 0$ are $\alpha_+ = 2$ (regular $L^2$ branch $\psi \sim y^2$, corresponding to $u \sim y$) and $\alpha_- = -1$ (singular non-$L^2$ branch $\psi \sim y^{-1}$, corresponding to $u \sim y^{-2}$). At $y \to \infty$, $V_{\mathrm{eff}}(y) \ge y^2/16 - 3/4 - 2/y^2 \to +\infty$ places $y = \infty$ in the limit-point case with compact resolvent [RS78, Theorem XIII.67].

For any non-constant regular solution $f$ of (5) ($a_1 = f'(0) \ne 0$, which is $C^\infty$ on $(0, \infty)$ by the non-singular ODE, and analytic near $0$ for slopes covered by Proposition \ref{prop:origin} or via the convergent odd power series (7)-(9)), differentiating $y^2 f'' + (2y - y^3/2)f' - \sin(2f) = 0$ on $(0, \infty)$ and multiplying by $y$ yields $A(y f') = -y f'$ with $g(y) := y f'(y) \not\equiv 0$ and $g(y) = a_1 y + O(y^3)$ near $0$. Whenever $f$ is bounded at infinity, writing $p(y) := y^2 e^{-y^2/4}$ gives $(p f')' = e^{-y^2/4}\sin(2f) \in L^1([1, \infty))$, so $p(y) f'(y)$ has a finite limit $L$ as $y \to \infty$. If $L \ne 0$, then $f'(y) \sim L y^{-2} e^{y^2/4}$, contradicting boundedness of $f$; hence $L = 0$ and
$$p(y) f'(y) = -\int_y^\infty e^{-s^2/4}\sin(2f(s))\,ds \implies |f'(y)| \le \frac{e^{y^2/4}}{y^2}\int_y^\infty e^{-s^2/4}\,ds \le \frac{2}{y^3} \quad (y \ge 1),$$
so $g(y) = y f'(y) = O(y^{-2}) \in L^2((0, \infty), \rho\,dy)$, proving $A g = -g$ with $\lambda = -1$ in the discrete spectrum.

Uniqueness at the singular origin $y = 0$ also holds classically. If $f, \tilde{f} \in C^2((0, \delta]) \cap C^1([0, \delta])$ solve (1) with $f(0) = \tilde{f}(0) = 0$ and $f'(0) = \tilde{f}'(0) = a$, then $h(y) := (f(y) - \tilde{f}(y))/y$ satisfies $h(0) = 0$, $y h'(y) = (f' - \tilde{f}') - h(y) \to 0$ as $y \to 0^+$, and
$$h'' + \left(\frac{4}{y} - \frac{y}{2}\right) h' = M(y)\,h, \qquad M(y) := \frac{2\cos(2\theta(y)) - 2}{y^2} + \frac{1}{2},$$
where $\theta(y)$ lies between $f(y)$ and $\tilde{f}(y)$. Since $|f(y)|, |\tilde{f}(y)| \le C y$ on $[0, \delta]$, $|M(y)| \le K$ is bounded on $(0, \delta]$. Multiplying by $y^4 e^{-y^2/4}$ gives $(y^4 e^{-y^2/4} h')' = y^4 e^{-y^2/4} M(y) h$ with $\lim_{t \to 0^+} t^4 e^{-t^2/4} h'(t) = 0$. Integrating twice from $0$ to $t$ and then $0$ to $y$ yields
$$|h'(t)| \le \frac{K e^{\delta^2/4}}{5}\,t\,\|h\|_{\infty,[0,\delta]}, \qquad |h(y)| \le \frac{K e^{\delta^2/4}}{10}\,y^2\,\|h\|_{\infty,[0,\delta]},$$
so choosing $\delta > 0$ with $K e^{\delta^2/4} \delta^2 < 10$ forces $h \equiv 0$ on $[0, \delta]$ and hence $f \equiv \tilde{f}$ on $(0, \infty)$. Thus the convergent power series below represents the unique regular solution of (1) with $f'(0) = a_1$.

On a disk $|y| < R$ near the origin, expand the regular solutions and trigonometric composites in power series:
$$f(y) = \sum_{m \ge 1,\;\mathrm{odd}} f_m y^m, \qquad S(y) := \sin(2f(y)) = \sum_{m \ge 1,\;\mathrm{odd}} S_m y^m,$$
$$C(y) := \cos(2f(y)) = \sum_{m \ge 0,\;\mathrm{even}} C_m y^m, \qquad v(y) = \sum_{m \ge 1,\;\mathrm{odd}} v_m y^m, \qquad u(y) = \sum_{m \ge 1,\;\mathrm{odd}} u_m y^m.$$
Initializing $f_1 = a_1$, $C_0 = 1$, $S_1 = 2 a_1$, $v_1 = 1$, $u_1 = 1$, the differential identities $S' = 2 f' C$ and $C' = -2 f' S$ yield exact Cauchy-product recurrences for $m \ge 2$:
- for even $m \ge 2$:
  $$C_m = -\frac{2}{m} \sum_{1 \le j < m,\;\mathrm{odd}} j f_j S_{m - j}, \tag{7}$$
- for odd $m \ge 3$, separating out the $j = m$ term $2 f_m$ from $S_m$:
  $$S_m = 2 f_m + \widetilde{S}_m, \qquad \widetilde{S}_m := \frac{2}{m} \sum_{1 \le j < m,\;\mathrm{odd}} j f_j C_{m - j}, \tag{8}$$
  and substituting into (5) and (6) gives, with denominator $d_m := m(m + 1) - 2 = (m - 1)(m + 2) > 0$,
  $$f_m = \frac{\frac{m - 2}{2} f_{m - 2} + \widetilde{S}_m}{d_m}, \qquad v_m = \frac{\frac{m - 2}{2} v_{m - 2} + 2 \sum_{2 \le k < m,\;\mathrm{even}} C_k v_{m - k}}{d_m}, \tag{9}$$
  $$u_m = \frac{\bigl(\frac{m - 2}{2} - \lambda\bigr) u_{m - 2} + 2 \sum_{2 \le k < m,\;\mathrm{even}} C_k u_{m - k}}{d_m}. \tag{10}$$

With the exact odd recurrences (7)-(10) in hand, we now establish the finite-to-infinite majorant bounds that rigorously close the origin ball $[0, 0.002]$.

## Rigorous finite-to-infinite majorant bounds on $[0, 0.002]$ {#sec.majorant}

```{=latex}
\begin{proposition}[Origin-ball majorant and positivity on {$(0, 0.002]$}]\label{prop:origin}
```

Fix the IEEE-754 binary64 constants used in `cert_shrinker_s3.c`: $R = 0\mathrm{x}1.0624\mathrm{dd}2\mathrm{f}1\mathrm{a}9\mathrm{fcp}{-8}$ ($0.004 < R < 0.004001$), $y_0 = R/2 = 0\mathrm{x}1.0624\mathrm{dd}2\mathrm{f}1\mathrm{a}9\mathrm{fcp}{-9} > 0.002$, $\gamma = 2 R$, $\alpha = 0\mathrm{x}1.\mathrm{ccccccccccccdp}{-2}$ ($0.45 \le \alpha < 0.451$), and truncation order $M = 52$ ($26$ odd terms $m = 1, 3, \dots, 51$). Assume $|\lambda| \le 1$ and $a_1$ lies in the outward-rounded initial Krawczyk interval $[29.276441685581616,\, 29.276443685581619]$ enclosing the binary64 box $[0\mathrm{x}1.\mathrm{d}46\mathrm{c}4\mathrm{e}1\mathrm{ded}2\mathrm{fcp}{+4},\, 0\mathrm{x}1.\mathrm{d}46\mathrm{c}5036\mathrm{cc}23\mathrm{ep}{+4}]$ (formed by outward-adding $\pm 10^{-6}$ to $29.2764426855816175$). If the finite base inequalities
$$|f_m| R^m \le \frac{\alpha}{m^2 2^m}, \qquad |v_m| R^m \le \frac{\gamma}{2^m}, \qquad |u_m| R^m \le \frac{\gamma}{2^m} \qquad (m \in \{1, 3, 5, 7\}), \tag{11}$$
$$(|C_k| + |S_k|) R^k \le \frac{1}{2^k} \qquad (1 \le k \le 6) \tag{12}$$
hold, then (11) and (12) hold for **all** $m, k \ge 1$ by induction. In particular, on $[0, y_0]$ (and hence $[0, 0.002] \subset [0, y_0]$):
1. The series truncation remainders beyond $M = 52$ (starting at $m = 53$) satisfy
   $$\sum_{m \ge 53,\;\mathrm{odd}} |f_m| y_0^m \le 10^{-28}, \qquad \sum_{m \ge 53,\;\mathrm{odd}} m |f_m| y_0^{m - 1} \le 10^{-24},$$
   $$\sum_{m \ge 53,\;\mathrm{odd}} \max(|v_m|, |u_m|) y_0^m \le 10^{-28}, \qquad \sum_{m \ge 53,\;\mathrm{odd}} m \max(|v_m|, |u_m|) y_0^{m - 1} \le 10^{-24}.$$
2. For every $y \in (0, y_0]$, $u(y) \ge (14/15) y > 0$ (zero interior zeros on $(0, y_0]$) and $0 < f_1(y) < \pi/2$ with $f_1'(y) > 0$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.origin
label: PROVED
certificate: results/cert_O2.txt
-->

*Proof.* Define the normalized quantities $F_m := |f_m| R^m$, $V_m := |v_m| R^m$, $U_m := |u_m| R^m$, and $E_k := (|C_k| + |S_k|) R^k$. The finite base cases $F_m, V_m, U_m$ ($m \in \{1, 3, 5, 7\}$) and $E_k$ ($1 \le k \le 6$) are verified directly in interval arithmetic across the entire initial Krawczyk box.

First, for any $m \ge 7$, $\sum_{1 \le j < m,\;\mathrm{odd}} \frac{1}{j} \le 1 + \frac{1}{2} + \frac{1}{3} + \frac{1}{4} + \frac{1}{5} + \frac{1}{6} + \frac{m - 7}{7} = \frac{49}{20} + \frac{m - 7}{7}$ (using $1/j \le 1/7$ for each odd $j \ge 7$), so dividing by $m \ge 7$ gives
$$\frac{1}{m}\sum_{1 \le j < m,\;\mathrm{odd}} \frac{1}{j} \le \frac{49/20}{7} + \frac{1}{7} = \frac{69}{140} < \frac{1}{2}$$
(verified in Lean `origin_majorant_rational_checks`). Consequently, whenever $F_j \le \frac{\alpha}{j^2 2^j}$ and $E_{m - j} \le 2^{-(m - j)}$ hold for odd $1 \le j < m$ ($m \ge 7$),
$$\frac{2}{m} \sum_{1 \le j < m,\;\mathrm{odd}} j F_j E_{m - j} \le \frac{2\alpha}{m 2^m} \sum_{1 \le j < m,\;\mathrm{odd}} \frac{1}{j} \le 2\alpha \cdot \frac{69}{140} \cdot 2^{-m} = \frac{69}{70}\alpha\,2^{-m}.$$
(At exact $\alpha = 0.45 = 9/20$, $\frac{69}{70}\alpha = \frac{621}{1400}$; for the binary64 constant $\alpha < 0.451$, $\frac{69}{70}\alpha < 0.445 < 1$.)

This closes $E_7$ immediately: since $C_7 = 0$ and $S_7 = 2 f_7 + \widetilde{S}_7$ by (8), using the verified bound $F_7 \le \frac{\alpha}{49 \cdot 2^7}$ and the convolution bound $|\widetilde{S}_7| R^7 \le \frac{69}{70}\alpha\,2^{-7}$ gives
$$E_7 = |S_7| R^7 \le 2 F_7 + |\widetilde{S}_7| R^7 \le \left(\frac{2\alpha}{49} + \frac{69}{70}\alpha\right) 2^{-7} < \left(\frac{0.902}{49} + \frac{69}{70}\cdot 0.451\right) 2^{-7} < 2^{-7}$$
(at exact $\alpha = 0.45$, $\bigl(\frac{0.9}{49} + \frac{621}{1400}\bigr) 2^{-7} < 2^{-7}$).

Now proceed inductively for $m \ge 8$, assuming the bounds hold for all odd $j < m$ and all $k < m$:
- For even $m \ge 8$, $S_m = 0$, so $E_m = |C_m| R^m \le \frac{69}{70}\alpha\,2^{-m} < 2^{-m}$.
- For odd $m \ge 9$, $|\widetilde{S}_m| R^m \le \frac{69}{70}\alpha\,2^{-m}$. Meanwhile, since $F_{m-2} \le \frac{\alpha}{(m-2)^2 2^{m-2}}$ and $R < 0.004001$, the drift term satisfies
  $$\frac{m - 2}{2} R^2 F_{m - 2} \le \frac{2 R^2}{m - 2}\,\frac{\alpha}{2^m} \le \frac{3.202 \times 10^{-5}}{7}\,\frac{\alpha}{2^m} < 10^{-5} \alpha\,2^{-m}.$$
  Because $d_m = m^2 + m - 2 > m^2$ for all $m \ge 3$ and $\frac{69}{70} + 10^{-5} < 1$, (9) yields $F_m \le \frac{m^2}{d_m}\left(\frac{69}{70} + 10^{-5}\right)\frac{\alpha}{m^2 2^m} < \frac{\alpha}{m^2 2^m}$.
- For odd $m \ge 9$, $E_m = |S_m| R^m \le 2 F_m + |\widetilde{S}_m| R^m \le \left(\frac{2\alpha}{m^2} + \frac{69}{70}\alpha\right) 2^{-m} \le \left(\frac{0.902}{81} + \frac{69}{70}\cdot 0.451\right) 2^{-m} < 2^{-m}$.

Finally, for $u_m$ and $v_m$ at odd $m \ge 9$ with $|\lambda| \le 1$:
$$|u_m| R^m \le \frac{\bigl(\frac{m - 2}{2} + 1\bigr) R^2 U_{m - 2} + 2 \sum_{2 \le k < m,\;\mathrm{even}} E_k U_{m - k}}{d_m}.$$
Using $U_{m - k} \le \gamma 2^{-(m - k)}$, $E_k \le 2^{-k}$, and $k$ ranging over at most $(m - 1)/2$ even integers gives $2 \sum_{2 \le k < m,\;\mathrm{even}} E_k U_{m - k} \le \frac{(m - 1)\gamma}{2^m}$. Meanwhile $\bigl(\frac{m}{2}\bigr) R^2 U_{m - 2} \le \frac{2 m R^2 \gamma}{2^m}$. Dividing by $d_m = (m - 1)(m + 2)$ gives
$$U_m \le \frac{\gamma}{2^m} \left(\frac{1}{m + 2} + \frac{2 m R^2}{(m - 1)(m + 2)}\right) \le \frac{\gamma}{2^m} \left(\frac{1}{11} + \frac{18 \cdot 1.601 \times 10^{-5}}{88}\right) < \frac{\gamma}{2^m},$$
and the identical bound with $\lambda = 0$ holds for $V_m$.

For part (1), since $y_0 / R = 1/2$ exactly in binary64, $|f_m| y_0^m = F_m 2^{-m} \le \frac{\alpha}{m^2} 4^{-m}$ and $\max(|v_m|, |u_m|) y_0^m \le \gamma 4^{-m}$. Summing geometric tails from $m = 53$ ($4^{-53} \approx 1.23 \times 10^{-32}$) gives sums bounded by $< 10^{-35}$ ($f$ value), $< 10^{-31}$ ($f'$), $< 1.06 \times 10^{-34}$ ($u, v$ values), and $< 10^{-29}$ ($u', v'$), well inside the stated pads $10^{-28}$ and $10^{-24}$ even under binary rounding. For part (2), since $|u_m| y_0^{m - 1} = \frac{|u_m| R^m}{R} (y_0/R)^{m - 1} \le \frac{\gamma}{R} 2^{-m} 2^{-(m - 1)} = \frac{2\gamma}{R} 4^{-m} = 4 \cdot 4^{-m}$, for every $y \in (0, y_0]$,
$$\frac{u(y)}{y} \ge 1 - \sum_{m \ge 3,\;\mathrm{odd}} |u_m| y^{m - 1} \ge 1 - \frac{2\gamma}{R} \sum_{m \ge 3,\;\mathrm{odd}} 4^{-m} = 1 - 4 \cdot \frac{1/64}{1 - 1/16} = 1 - \frac{4}{60} = \frac{14}{15} > 0,$$
and similarly using $m |f_m| y_0^{m - 1} \le \frac{2\alpha}{m R} 4^{-m}$,
$$\sum_{m \ge 3,\;\mathrm{odd}} m |f_m| y_0^{m - 1} \le \frac{2\alpha}{3 R} \sum_{m \ge 3,\;\mathrm{odd}} 4^{-m} = \frac{2\alpha}{3 R \cdot 60} < 1.26 < 25 \le a_1$$
(at exact $\alpha = 0.45, R = 0.004$, this bound equals $1.25$), proving $f_1'(y) > 0$ and $0 < f_1(y) < \pi/2$ on $(0, y_0]$. $\square$

The C99 certifier executes the base verification (11)-(12) and evaluates the $26$-odd-term ($M = 52$) origin polynomials on $[a_1]$ at $y_0 = R/2$ with explicit remainder intervals $\pm 10^{-28}$ and $\pm 10^{-24}$.

# Infinity contraction chart and 2D Krawczyk uniqueness {#sec.infinity}

## Exact tail fixed-point operator $T_{c_\infty}$ and impossibility of $\pi/2$ {#sec.inf-op}

Writing $f(y) = c_\infty + \eta(y)$ with $\lim_{y \to \infty} \eta(y) = 0$, the shrinker ODE (1) becomes
$$\eta'' + \left(\frac{2}{y} - \frac{y}{2}\right)\eta' = \frac{\sin(2 c_\infty + 2\eta)}{y^2}. \tag{13}$$
First, without assuming any $o(1/y)$ differentiability, integrability of $\bigl(y^2 e^{-y^2/4} f'(y)\bigr)' = e^{-y^2/4}\sin(2f(y))$ on $[1, \infty)$ implies that $p(y) f'(y) := y^2 e^{-y^2/4} f'(y)$ has a finite limit $L$ as $y \to \infty$. Boundedness of $f$ forces $L = 0$, so integrating inward from $+\infty$ kills the exponentially growing homogeneous mode $e^{+y^2/4}$, yielding $|f'(y)| \le 2/y^3$, $|f(y) - c_\infty| \le 1/y^2$ (ruling out any nontrivial $c/y$ term), and the exact integral fixed-point equation $\eta = T_{c_\infty}\eta$ with $T_{c_\infty}$ defined in (4).

```{=latex}
\begin{proposition}[Infinity contraction chart on {$[Y_m, \infty)$} and exclusion of {$c_\infty = \pi/2$}]\label{prop:infchart}
```

For every $Y_m > \sqrt{2}$ and every $c_\infty \in \mathbb{R}$, the operator $T_{c_\infty}$ in (4) maps $C_b([Y_m, \infty))$ into itself and satisfies:
1. For all $\eta_1, \eta_2 \in C_b([Y_m, \infty))$,
   $$\|T_{c_\infty}\eta_1 - T_{c_\infty}\eta_2\|_\infty \le \frac{2}{Y_m^2} \|\eta_1 - \eta_2\|_\infty,$$
   and on the finite weighted-norm space $C_{y^2}([Y_m, \infty)) := \{\eta \in C([Y_m, \infty)) : \|\eta\|_{y^2} := \sup_{y \ge Y_m} y^2 |\eta(y)| < \infty\}$, $\|T_{c_\infty}\eta_1 - T_{c_\infty}\eta_2\|_{y^2} \le \frac{1}{Y_m^2} \|\eta_1 - \eta_2\|_{y^2}$. At $Y_m = 6$, $\mathrm{Lip}_\infty \le 2/36 = 1/18 < 1$ and $\mathrm{Lip}_{y^2} \le 1/36 < 1$.
2. The unique fixed point $\eta_*$ of $T_{c_\infty}$ satisfies
   $$|\eta_*(y)| \le \frac{|\sin(2 c_\infty)|}{y^2 - 2} \qquad \text{for all } y \ge Y_m,$$
   and $f_+(y) = c_\infty + \eta_*(y)$ is $C^\infty$ on $[Y_m, \infty)$ solving (1) with $\lim_{y \to \infty} f_+(y) = c_\infty$ and $f_+'(y) = O(y^{-3})$.
3. If $c_\infty = \pi/2$, then $\sin(2 c_\infty) = 0$, so $T_{\pi/2}(0) = 0$ and contraction forces $\eta_* \equiv 0$, i.e. $f \equiv \pi/2$ identically on $[Y_m, \infty)$ and hence by uniqueness of the ODE on $(0, \infty)$, contradicting $f(0) = 0$. Thus $c_\infty \ne \pi/2$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.infchart
label: PROVED
certificate: results/cert_O2.txt
-->

*Proof.* For every $t > 0$ and $k \ge 0$, using $1 \le s/t$ on $s \in [t, \infty)$ gives the elementary Gaussian tail estimate
$$\int_t^\infty e^{-s^2/4}\,ds \le \int_t^\infty \frac{s}{t}\,e^{-s^2/4}\,ds = \frac{2}{t}\,e^{-t^2/4}, \qquad \int_t^\infty s^{-2} e^{-s^2/4}\,ds \le \frac{1}{t^2} \int_t^\infty \frac{s}{t}\,e^{-s^2/4}\,ds = \frac{2}{t^3}\,e^{-t^2/4}. \tag{14}$$
Since $|\sin(2 c_\infty + 2\eta_1(s)) - \sin(2 c_\infty + 2\eta_2(s))| \le 2|\eta_1(s) - \eta_2(s)|$, applying (14) to (4) yields, for every $y \ge Y_m$,
$$|(T_{c_\infty}\eta_1)(y) - (T_{c_\infty}\eta_2)(y)| \le 2\|\eta_1 - \eta_2\|_\infty \int_y^\infty \frac{e^{t^2/4}}{t^2} \cdot \frac{2}{t} e^{-t^2/4}\,dt = 2\|\eta_1 - \eta_2\|_\infty \int_y^\infty \frac{2}{t^3}\,dt = \frac{2}{y^2} \|\eta_1 - \eta_2\|_\infty.$$
Taking the supremum over $y \ge Y_m$ proves $\mathrm{Lip}_\infty \le 2/Y_m^2$. In the $y^2$-weighted norm on $C_{y^2}([Y_m, \infty))$, $|\eta_1(s) - \eta_2(s)| \le s^{-2}\|\eta_1 - \eta_2\|_{y^2}$ combined with the second bound in (14) gives
$$|(T_{c_\infty}\eta_1)(y) - (T_{c_\infty}\eta_2)(y)| \le 2\|\eta_1 - \eta_2\|_{y^2} \int_y^\infty \frac{2}{t^5}\,dt = \frac{1}{y^4}\|\eta_1 - \eta_2\|_{y^2} \le \frac{1}{Y_m^2 y^2}\|\eta_1 - \eta_2\|_{y^2},$$
yielding $\mathrm{Lip}_{y^2} \le 1/Y_m^2 = 1/36 < 1$ (since $\int_y^\infty 4 t^{-5}\,dt = y^{-4}$).

For part (2), since $|(T_{c_\infty}0)(y)| \le |\sin(2c_\infty)| \int_y^\infty \frac{2}{t^3}\,dt = \frac{|\sin(2c_\infty)|}{y^2}$, working on $C_b([y, \infty))$ gives $\|(1 - T_{c_\infty})0\|_\infty \le |\sin(2c_\infty)| / y^2$, so the Banach fixed-point a posteriori bound (formalized in Lean `banach_residual_bound`) implies
$$|\eta_*(y)| \le \frac{\|(T_{c_\infty}0)\|_{\infty,[y,\infty)}}{1 - 2/y^2} \le \frac{|\sin(2 c_\infty)|}{y^2 - 2}. \tag{15}$$
Differentiating (4) directly shows $\eta_*'(y) = -\frac{e^{y^2/4}}{y^2}\int_y^\infty e^{-s^2/4}\sin(2c_\infty + 2\eta_*(s))\,ds = O(y^{-3})$ and $\eta_*$ satisfies (13) classically. Part (3) follows immediately from `spec_correction_pi_half_trivial` in Lean: $T_{\pi/2}(0) = 0$ and $\mathrm{Lip}_\infty < 1$ force $\eta_* \equiv 0$. $\square$

## Asymptotic expansion at $Y_{\mathrm{tail}} = 14$ and 2D Krawczyk matching at $Y_m = 6$ {#sec.krawczyk}

To enclose $\bigl(f_+(6; c_\infty), f_+'(6; c_\infty)\bigr)$ and its $c_\infty$-partial derivatives $(\partial_{c_\infty} f_+, \partial_{c_\infty} f_+')$ (final box half-widths at $Y_m = 6$ are $5.065 \times 10^{-11}$ for $f_+$ and $2.856 \times 10^{-10}$ for $\partial_{c_\infty} f_+$, including parameter variation across the certified $c_\infty$ enclosure), we evaluate a degree-$K$ ($K = 12$) asymptotic expansion in $z = y^{-2}$ at $Y_{\mathrm{tail}} = 14.0$ ($Y_{\mathrm{tail}}^2 = 196$, $\mathrm{Lip}_\infty \le 2/196 = 1/98$):
$$P(y; c_\infty) := \sum_{k = 0}^K g_k y^{-2k}, \qquad g_0 = c_\infty, \qquad g_k = \frac{S_{k - 1} - 2(k - 1)(2k - 3) g_{k - 1}}{k} \quad (k \ge 1), \tag{16}$$
where $S_k, C_k$ are the coefficients of $\sin(2P)$ and $\cos(2P)$ in $z = y^{-2}$, and the coefficients $g_{c,k} = \partial_{c_\infty} g_k$ of $P_c := \partial_{c_\infty} P$ satisfy the differentiated recurrence. For $z \in [0, Y_{\mathrm{tail}}^{-2}]$, shifting $P(z)$ and running the trigonometric recurrence on $[0, Y_{\mathrm{tail}}^{-2}]$ bounds the Lagrange remainder of $\sin(2P(y))$ at order $z^K$, yielding an explicit residual supremum $r_{\mathrm{abs}} = \sup_{z \in [0, z_0]} \bigl|2K(2K-1) g_K z^K - \mathrm{rem}_{S,K} z^K\bigr|$ such that
$$|(\mathcal{L} P - \sin(2P)/y^2)(y)| \le \frac{r_{\mathrm{abs}}}{y^2} \quad (y \ge Y_{\mathrm{tail}}) \implies E := \|f_+ - P\|_{\infty,[14,\infty)} \le \frac{r_{\mathrm{abs}}}{194},$$
and $|f_+'(14) - P'(14)| \le \frac{2}{14^3}(2 E + r_{\mathrm{abs}})$.

For the $c_\infty$-sensitivity $q := \partial_{c_\infty} f_+$, consider the $C^1$ map $\Phi(c, \eta) := \eta - T_c(\eta)$ on $\mathbb{R} \times C_b([14, \infty))$. Since $\|D_\eta T_c(\eta)\|_\infty \le 2/196 = 1/98 < 1$, the Fréchet derivative $D_\eta \Phi(c, \eta) = I - D_\eta T_c(\eta)$ is uniformly invertible with $\|(I - D_\eta T_c(\eta))^{-1}\|_\infty \le 98/97$. By the Banach Implicit Function Theorem, $c \mapsto \eta_*(\cdot; c)$ and $f_+(\cdot; c) = c + \eta_*(\cdot; c)$ are $C^1$ in $c$, and differentiating $\eta_* = T_c(\eta_*)$ shows that $q = 1 + \partial_c \eta_*$ solves the linear fixed-point equation $q = 1 + D_\eta T_c(\eta_*) q$, hence $\|q\|_{\infty,[14,\infty)} \le 98/97$. Differentiating the error equation for $\delta q := q - P_c$ yields
$$\mathcal{L}(\delta q) = \frac{2\cos(2P)\,\delta q + 2\bigl(\cos(2f_+) - \cos(2P)\bigr)\,q - r_c(y)}{y^2},$$
where $|r_c(y)| \le r_{c,\mathrm{abs}}$ is the polynomial derivative residual bound. Putting $2\cos(2P)$ on $\delta q$ preserves the contraction factor $2/196$ (denominator $194$), while the difference term satisfies
$$\bigl|2\bigl(\cos(2f_+) - \cos(2P)\bigr)\,q\bigr| = \bigl|-4\sin(2\xi)\,(f_+ - P)\,q\bigr| \le 4|\sin(2\xi)|\,\|q\|_\infty\,E$$
for an intermediate value $\xi(y)$ between $f_+(y)$ and $P(y)$. Throughout the initial Krawczyk box $X_1$, (15) gives $|f_+(y) - c_\infty| \le 1/194 < 0.0052$, and `tail_asymptotic_cert` explicitly verifies $E < 0.0001$, so both $f_+$ and $P$ lie within $0.006$ of $c_\infty$ on $[14, \infty)$, yielding $|\sin(2\xi)| < 0.38$ and coupling $4(0.38)(98/97)E < 2 E$. In code, `tail_asymptotic_cert` directly encloses $\xi \in P([0, z_0]) + [-E, E]$, verifies both $E < 0.0001$ and $4|\sin(2\xi)|(98/97) < 2$, and bounds $|\delta q(14)| \le (r_{c,\mathrm{abs}} + 4|\sin(2\xi)|(98/97)E)/194$ and $|\delta q'(14)| \le \frac{2}{14^3}(2\,\mathrm{err}_{fc} + r_{c,\mathrm{abs}} + 4|\sin(2\xi)|(98/97)E)$. We then propagate these rigorous enclosures backward from $Y_{\mathrm{tail}} = 14.0$ to $Y_m = 6.0$ in $161$ steps of the degree-18 Lohner-QR integrator ($160$ steps of binary64 $-0.05$ under upward rounding plus a short cleanup step to $6.0$).

```{=latex}
\begin{proposition}[Certified 2D Krawczyk existence, local uniqueness, and tail monotonicity]\label{prop:krawczyk}
```

Let $X = [a_{\mathrm{lo}}, a_{\mathrm{hi}}] \times [c_{\mathrm{lo}}, c_{\mathrm{hi}}] \subset \mathbb{R}^2$ be the outward-rounded initial candidate box $[0\mathrm{x}1.\mathrm{d}46\mathrm{c}4\mathrm{e}1\mathrm{ded}2\mathrm{fcp}{+4},\, 0\mathrm{x}1.\mathrm{d}46\mathrm{c}5036\mathrm{cc}23\mathrm{ep}{+4}] \times [0\mathrm{x}1.62\mathrm{e}2\mathrm{fcd}849\mathrm{a}15\mathrm{p}{+0},\, 0\mathrm{x}1.62\mathrm{e}31\mathrm{e}6638\mathrm{e}2\mathrm{dp}{+0}]$, enclosed in the outward decimal hulls $[29.276441685581616,\, 29.276443685581619] \times [1.3862760570569936,\, 1.386278057056994]$ (centered at $(29.2764426855816175,\, 1.3862770570569938)$ with outward binary64 radius $10^{-6}$ in each coordinate), and let $F(a, c) := \bigl(f_-(6; a) - f_+(6; c),\, f_-'(6; a) - f_+'(6; c)\bigr)^T$. Running the interval Krawczyk operator
$$K(X) := x_0 - Y F(x_0) + \bigl(I - Y\,DF(X)\bigr)(X - x_0), \qquad x_0 = \mathrm{mid}(X), \quad Y \approx DF(x_0)^{-1},$$
verifies $\|I - Y\,DF(X)\|_\infty < 1$ and strict interior inclusion $K(X) \subset \mathrm{int}(X)$ on the first two iterations (one strict inclusion suffices; a third iteration reaches the remainder floor and safely breaks, keeping the iteration-2 enclosure), contracting $X$ to the certified enclosure in Theorem \ref{thm:main} (radii $\le 4.465 \times 10^{-11}$ in $a_1$ and $\le 5.213 \times 10^{-11}$ in $c_\infty$). Hence there exists a **unique** zero $(a_1, c_\infty) \in X$ of $F$. Moreover, across $[6, \infty)$,
$$|\eta_*(y)| \le \frac{|\sin(2 c_\infty)|}{y^2 - 2} \le \frac{|\sin(2 c_\infty)|}{34} < 0.011 \implies 0 < f_1(y) < \frac{\pi}{2}, \quad \sin(2 f_1(y)) > 0, \quad f_1'(y) < 0$$
for every $y \ge 6$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.krawczyk
label: PROVED
certificate: results/cert_O2.txt
-->

*Proof.* By the standard interval Krawczyk theorem (Moore [Moo66]; Tucker [Tuc11]), strict inclusion $K(X) \subset \mathrm{int}(X)$ with $\|I - Y\,DF(X)\|_\infty < 1$ on even a single iteration implies that $Y\,DF(x)$ (and hence both the preconditioner $Y$ and $DF(x)$) is invertible for all $x \in X$ and that $x \mapsto x - Y F(x)$ maps $X$ strictly into itself as a contraction, proving existence and uniqueness of a single root $(a_1, c_\infty) \in X$ of $F$. At $Y_m = 6$, the uncertified Jacobian condition number is $\mathrm{cond}_2(DF) \approx 1.823$, yielding two strict contractions before safely stopping at the remainder floor on the third pass. For tail monotonicity, since $c_\infty \in [1.3862770570, 1.3862770572]$, we have $2 c_\infty \in (2.7725, 2.7726) \subset (0, \pi)$ and $\sin(2 c_\infty) > 0$. By (15), for all $y \ge 6$, $f_1(y) \in [c_\infty - \delta, c_\infty + \delta]$ with $\delta = \sin(2 c_\infty)/34 < 0.011$, which is verified in interval arithmetic (`CERT_ERR_TAIL_MONO` gate) to lie strictly inside $(0, \pi/2)$ with $\sin(2 f_1(y)) > 0$ throughout $[6, \infty)$. Integrating $\bigl(y^2 e^{-y^2/4} f_1'(y)\bigr)' = e^{-y^2/4}\sin(2 f_1(y)) > 0$ from $y$ to $+\infty$ yields
$$f_1'(y) = -\frac{e^{y^2/4}}{y^2} \int_y^\infty e^{-s^2/4}\sin(2 f_1(s))\,ds < 0 \qquad \text{for all } y \ge 6. \quad \square$$

# Lohner-QR propagation, profile topology, and Sturm oscillation count {#sec.sturm}

To propagate the certified origin state $\bigl(f_1(y_0), f_1'(y_0)\bigr)$, the variational state $\bigl(v(y_0), v'(y_0)\bigr)$, and the Sturm state $\bigl(u(y_0), u'(y_0)\bigr)$ across $[y_0, 6.0]$ without wrapping-effect blowup, `cert_shrinker_s3.c` implements a degree-$18$ Lohner parallelepiped interval Taylor integrator [Loh87] across $362$ adaptive steps ($h = \min(0.04 y,\, 0.025)$):
1. At each step $[y, y + h]$, an explicit Picard fixed-point iteration updates both components from the previous candidate box to compute rigorous coarse enclosure boxes $(B_f, B_{f'})$, $(B_v, B_{v'})$, and $(B_u, B_{u'})$ over the entire step interval $t \in [0, h]$.
2. Polynomial recurrences evaluate degree-$18$ Taylor polynomials at the step center (plus degree-$18$ automatic differentiation of the Taylor polynomial on the step box to enclose the polynomial Jacobian $S$ via the mean-value theorem), while degree-$19$ evaluation on $([y, y+h], B_f, B_{f'})$ bounds the exact Lagrange remainder $f^{(19)}(\xi) h^{19} / 19!$ uniformly over the coarse box (and likewise for $v$ and $u$).
3. Column normalization in double precision (with conditional Gram-Schmidt orthogonalization when $|\det| < 0.01$) followed by rigorous interval inversion $Q_{\mathrm{next}}^{-1}$ updates the parallelepiped representation $m + Q z$, preventing coordinate-axis wrapping across the steep initial transition near $y \in [0.002, 0.3]$.

Propagating this degree-$18$ Lohner enclosure over the full certified initial-slope interval yields the following finite-domain root and endpoint bounds.

```{=latex}
\begin{proposition}[Profile crossings on {$(0, \infty)$} and Sturm zeros on {$(0, 6]$}]\label{prop:sturm}
```

Propagating over the full certified enclosure $[a_1]$ across $[y_0, 6.0]$ yields:
1. **Profile topology of $f_1$:** On $(0, 6]$, $f_1(y) = \pi/2$ has **exactly $2$** simple interior crossings $y_{\mathrm{eq},1} < y_{\mathrm{eq},2}$ (with $f_1'(y) > 0$ throughout the step containing $y_{\mathrm{eq},1}$ and $f_1'(y) < 0$ throughout the step containing $y_{\mathrm{eq},2}$) and $f_1'(y) = 0$ has **exactly $1$** simple interior zero $y_{\mathrm{stat}} \in (y_{\mathrm{eq},1}, y_{\mathrm{eq},2})$ (with $f_1''(y) < 0$ throughout the step containing $y_{\mathrm{stat}}$). Combined with $f_1(y) \in (0, \pi/2)$ and $f_1'(y) < 0$ on $[6, \infty)$ (Proposition \ref{prop:krawczyk}), $f_1$ has exactly $2$ equator crossings and $1$ stationary point on $(0, \infty)$.
2. **Sturm zeros of $(A - 0.4)u = 0$ on $(0, 6]$:** Over $[y_0, 6.0]$, the regular solution $u(y)$ has **exactly $2$** simple interior zeros $y_1 < y_2$ (with $u'(y) < 0$ across the $y_1$ step and $u'(y) > 0$ across the $y_2$ step), stays strictly sign-definite on every non-crossing step, and satisfies $u(6) > 0.09087 > 0$ and $w(6) = u'(6)/u(6) > 1.7504 > 5/3$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.sturm
label: PROVED
certificate: results/cert_O2.txt
-->

*Proof.* On every non-crossing step $[y_k, y_{k+1}]$, evaluating the degree-$18$ Taylor enclosure plus Lagrange remainder over $t \in [0, h_k]$ certifies strict sign definiteness of $f_1(y) - \pi/2$, $f_1'(y)$, and $u(y)$ uniformly over the entire step interval (rejecting any step containing $0$ via `CERT_ERR_EQUATOR_COUNT` or `CERT_ERR_STURM_COUNT`). On each crossing step, opposite signs at the endpoints combined with strict sign definiteness of the corresponding derivative ($f_1'$, $f_1''$, or $u'$) uniformly over $[0, h_k]$ guarantee a unique simple root, which `refine_step_root` encloses via at most $48$ iterations of rigorous interval bisection. $\square$

# Riccati tail barrier and proof of $\lambda_2 > 0.4$ {#sec.riccati}

To close the unbounded interval $[6, \infty)$ rigorously without numerical truncation, set $w(y) := u'(y)/u(y)$ wherever $u(y) > 0$. From $(A - \lambda) u = 0$ at $\lambda = 2/5$, differentiating $w = u'/u$ yields the Riccati ODE
$$w'(y) = -w(y)^2 + \left(\frac{y}{2} - \frac{2}{y}\right) w(y) + \frac{2 \cos(2 f_1(y))}{y^2} - \frac{2}{5}. \tag{17}$$

```{=latex}
\begin{proposition}[Riccati tail barrier and non-$L^2$ divergence on {$[6, \infty)$}]\label{prop:riccati}
```

Define the explicit rational barrier function $b(y) := \frac{y}{2} - \frac{8}{y}$ for $y \ge 6$. Then:
1. $b(y) \ge b(6) = \frac{5}{3} > 0$ for all $y \ge 6$.
2. For every $y \ge 6$ and every real angle $f_1(y)$, at any point where $w(y) = b(y)$,
   $$w'(y) - b'(y) \ge \frac{21}{10} - \frac{58}{y^2} \ge \frac{21}{10} - \frac{58}{36} = \frac{22}{45} > 0.$$
3. Since $u(6) > 0$ and $w(6) > b(6) = 5/3$ (Proposition \ref{prop:sturm}), $w(y) > b(y) \ge 5/3 > 0$ holds for **all** $y \ge 6$. Consequently $u(y) > 0$ for all $y \ge 6$, $u$ satisfies the lower growth bound
   $$u(y) \ge u(6)\left(\frac{6}{y}\right)^8 e^{(y^2 - 36)/4} \qquad \text{for all } y \ge 6, \tag{18}$$
   and therefore $\int_6^\infty u(y)^2 y^2 e^{-y^2/4}\,dy = +\infty$, i.e. $u \notin L^2((0, \infty), \rho\,dy)$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.riccati
label: PROVED
certificate: results/cert_O2.txt
-->

*Proof.* For part (1), writing $y = 6 + t$ ($t \ge 0$), clearing the denominator $6y > 0$ gives
$$6y\left(b(y) - \frac{5}{3}\right) = 3y^2 - 10y - 48 = 3 t^2 + 26 t \ge 0,$$
verified algebraically in Lean (`barrier_ge_five_thirds_identity`). For part (2), note $b'(y) = \frac{1}{2} + \frac{8}{y^2}$. At any point $y \ge 6$ where $w(y) = b(y)$, substituting $w = y/2 - 8/y$ into (17) cancels the $y^2/4$ terms identically:
$$-b(y)^2 + \left(\frac{y}{2} - \frac{2}{y}\right) b(y) - \frac{1}{2} = \left(\frac{y}{2} - \frac{8}{y}\right)\frac{6}{y} - \frac{1}{2} = 3 - \frac{48}{y^2} - \frac{1}{2} = \frac{5}{2} - \frac{48}{y^2}.$$
Subtracting $b'(y) - \frac{1}{2} = \frac{8}{y^2}$ and $\lambda = \frac{2}{5}$, and using the universal cosine bound $\cos(2 f_1(y)) \ge -1$, we obtain
$$w'(y) - b'(y) = \frac{5}{2} - \frac{2}{5} - \frac{56 - 2 \cos(2 f_1(y))}{y^2} \ge \frac{21}{10} - \frac{58}{y^2}.$$
Writing $\frac{21}{10} - \frac{58}{y^2} = \frac{21 y^2 - 580}{10 y^2}$ at $y = 6 + t$ ($t \ge 0$) gives the numerator
$$21(6 + t)^2 - 580 = 21 t^2 + 252 t + 176 > 0,$$
so restoring the denominator $10 y^2 = 10(6 + t)^2 > 0$ yields $w'(y) - b'(y) \ge \frac{21 t^2 + 252 t + 176}{10(6 + t)^2} > 0$, which at $t = 0$ ($y = 6$) equals $176 / 360 = 22/45 > 0$ (formalized in Lean `riccati_diff_margin_identity` and `riccati_diff_with_cosine_pos`).

For part (3), suppose for contradiction that $w(y) \le b(y)$ for some $y \ge 6$, or that $u$ vanishes at some $y > 6$. Let $y_* := \inf \{ y \ge 6 : u(y) = 0 \text{ or } w(y) \le b(y) \}$. On $[6, y_*)$, $w(y) > b(y) > 0$ implies $u'(y) > 0$, so $u(y) \ge u(6) > 0$ cannot vanish at $y_*$ by continuity. Hence $u(y_*) > 0$, $w$ is $C^1$ near $y_*$, and by continuity $y_* > 6$ (since $w(6) > b(6)$), $w(y_*) = b(y_*)$, and $w(y) > b(y)$ for $y \in [6, y_*)$, which forces $w'(y_*) \le b'(y_*)$. Applying Lean's `riccati_first_exit_impossibility` yields a contradiction with $w'(y_*) > b'(y_*)$ from part (2).

Thus $w(y) > y/2 - 8/y$ holds for all $y \ge 6$. Integrating $u'(s)/u(s) > s/2 - 8/s$ over $[6, y]$ yields (18), so
$$u(y)^2 \rho(y) = u(y)^2 y^2 e^{-y^2/4} \ge u(6)^2 6^{16} e^{-18} y^{-14} e^{y^2/4} \xrightarrow[y \to \infty]{} +\infty,$$
proving $u \notin L^2((0, \infty), \rho\,dy)$. $\square$

*Proof of Theorem \ref{thm:main}.* Parts (1), (2), and (3) are established by Propositions \ref{prop:origin}, \ref{prop:infchart}, \ref{prop:krawczyk}, and \ref{prop:sturm}, with $\lambda_1 = -1$ identified as the exact second eigenvalue by the single interior zero $y_{\mathrm{stat}}$ of the gauge eigenmode $g(y) = y f_1'(y) \in L^2(\rho)$ [BB11, eq. (47)]. By Proposition \ref{prop:sturm} and Proposition \ref{prop:riccati}, the regular solution $u(y)$ of $(A - 2/5) u = 0$ has **exactly $2$** interior zeros on $(0, \infty)$ ($0 < y_1 < y_2 < 6$ and $u > 0$ on $[6, \infty)$). By Sturm oscillation theory for limit-point regular-singular Sturm-Liouville operators with compact resolvent [RS78], an eigenfunction at the $k$-th eigenvalue $\lambda_k$ (ordered $\lambda_0 < \lambda_1 < \lambda_2 < \cdots$) has exactly $k$ interior zeros on $(0, \infty)$, and the regular solution at any $\lambda > \lambda_2$ has at least $3$ interior zeros on $(0, \infty)$. Since $u$ at $\lambda = 2/5$ has only $2$ interior zeros, we have $\lambda_2 \ge 2/5$. Finally, if $\lambda_2 = 2/5$, then by simplicity of the spectrum and the unique regular Frobenius branch at $y = 0$, $u$ would have to be a scalar multiple of the $\lambda_2$-eigenfunction and thus lie in $L^2((0, \infty), \rho\,dy)$, contradicting $u \notin L^2(\rho)$ from Proposition \ref{prop:riccati}. Hence $\lambda_2 > 2/5 = 0.4$ strictly. $\square$

Figure 2 illustrates the Sturm oscillation comparison between the certified $\lambda = 0.4$ solution ($2$ interior zeros, $u(6) > 0$, $w(y) > b(y)$ on $[6, \infty)$) and the $\lambda = 0.50 > \lambda_2$ sabotage solution ($3$ interior zeros on $[0, 6.8]$ and $w(y)$ plunging below $b(y)$).

![Sturm oscillation count and Riccati tail barrier comparison. Left: scaled regular solution $\mathrm{arsinh}(120\,u(y))$ at $\lambda = 0.4$ (blue, exactly $2$ interior zeros $y_1, y_2$ and $u(6) > 0.0908$) compared against the $\lambda = 0.50$ sabotage solution (dashed vermilion, exhibiting a third interior zero near $y_3 \approx 6.359$ on $[0, 6.8]$). Right: Riccati logarithmic derivative $w(y) = u'(y)/u(y)$ at $\lambda = 0.4$ staying strictly above the subsolution barrier $b(y) = y/2 - 8/y$ on $[6, \infty)$ (shaded green margin, initial gap $w(6) - b(6) \approx 0.0837$, minimum crossing lower bound $22/45$ on $w' - b'$ at hypothetical contact $w = b$; actual $w'(6) - b'(6) < 0.44$ by (17)), while the $\lambda = 0.50$ sabotage curve drops below $b(y)$ and blows down to $-\infty$ at $y_3$.](figures/fig2_sturm_riccati_gap.pdf){width=98%}

<!-- audio-description
Two-panel Sturm oscillation and Riccati barrier figure. Panel (a) plots arsinh(120 u(y)) on [0, 7.0]: the certified lambda = 0.4 blue curve crosses zero only at y_1 near 0.2248 and y_2 near 1.7831 and grows positively past u(6) > 0.0908, whereas the dashed vermilion lambda = 0.50 curve crosses zero a third time near 6.359. Panel (b) plots w(y) = u'(y)/u(y) on [2.2, 9.2]: the blue lambda = 0.4 curve lies strictly above the green barrier b(y) = y/2 - 8/y across [6, infinity) with annotated initial gap w(6) - b(6) near 0.0837, while the dashed vermilion lambda = 0.50 curve drops below b(y) and diverges downward.
-->

Having closed the infinite tail analytically and verified the Sturm oscillation count, we next record the complete set of certified bounds alongside our independent numerical cross-check.

# Certified bounds and multi-verifier concordance {#sec.results}

Table 1 records all $15$ certified quantities from `results/cert_O2.txt` alongside their strictly outward-rounded decimal intervals (`floor` for lower endpoints, `ceil` for upper endpoints, verified to contain every exact binary64 hex interval by `code/check_outward_decimals.py`) and independent $40$-digit `mpmath` cross-check values from `results/mpmath_verification.txt`. Starting from the supplied high-precision candidate constants, the `mpmath` run verifies matching residual $|f_- - f_+| = 1.882 \times 10^{-29}$ and $|f_-' - f_+'| = 4.305 \times 10^{-29}$ at $Y_m = 6.0$ and strict membership of all $15/15$ values inside the C99 hexadecimal brackets.

```{=latex}
\begingroup\footnotesize\setlength{\tabcolsep}{4pt}
```

| Quantity | Certified decimal interval (outward) | `mpmath` (40-digit ref.) |
|:-----------|:--------------------------------------------------------------------:|:-------------------------:|
| $a_1$ | $[29.276442685536935,\, 29.276442685626229]$ | $29.276442685581617507$ |
| $c_\infty$ | $[1.3862770570048696,\, 1.3862770571091157]$ | $1.386277057056993836$ |
| $f_1(6)$ | $[1.395815882167807,\, 1.3958158822691032]$ | $1.395815882218455754$ |
| $f_1'(6)$ | $[-0.0030351281344606577,\, -0.0030351281327768522]$ | $-0.003035128133618744$ |
| $\delta f(6)$ | $[-0.00048114352842776321,\, -0.00048114331669513177]$ | $-0.000481143422561817$ |
| $\delta f'(6)$ | $[0.0003048613925155522,\, 0.00030486139626280254]$ | $0.000304861394389168$ |
| $y_{\mathrm{eq},1}$ | $[0.089305046460750395,\, 0.089305046462358693]$ | $0.089305046461520794$ |
| $y_{\mathrm{stat}}$ | $[0.22628094645759308,\, 0.22628094647408312]$ | $0.226280946466550864$ |
| $y_{\mathrm{eq},2}$ | $[0.94207633093435005,\, 0.94207633112061462]$ | $0.942076331022710496$ |
| $y_1$ | $[0.22475177106026192,\, 0.22475177109324196]$ | $0.224751771082548757$ |
| $y_2$ | $[1.7830642785175527,\, 1.7830642787038174]$ | $1.783064278608907419$ |
| $u(6)$ | $[0.090875053148502388,\, 0.090875053255965996]$ | $0.090875053202233906$ |
| $u'(6)$ | $[0.15906780305655823,\, 0.15906780324919287]$ | $0.159067803152874927$ |
| $w(6)$ | $[1.7504012086630091,\, 1.7504012128527083]$ | $1.750401210757857310$ |
| $w(6) - 5/3$ | $[0.083734541996342448,\, 0.083734546186041703]$ | $0.083734544091190644$ |

: Certified strictly outward-rounded decimal enclosures (`floor`/`ceil`) from `results/cert_O2.txt` compared with independent $40$-digit `mpmath` cross-check values from `results/mpmath_verification.txt` ($\delta f(6) := f_1(6) - c_\infty - \sin(2 c_\infty)/36$ and $\delta f'(6) := f_1'(6) + 2\sin(2 c_\infty)/216$).

```{=latex}
\endgroup
```

For lossless bit-exact reproducibility, Table 2 records the underlying IEEE-754 binary64 hexadecimal (`%a`) certificates archived in `results/cert_O2.txt`, together with the enclosed spectral parameter $\lambda_{\mathrm{target}} = 2/5$, the certified Lipschitz upper bounds ($2/36 = 1/18$ and $1/36$, chosen rather than claimed optimal), and the lower comparison bound $22/45$ on $w' - b'$ at hypothetical contact $w = b$ (at $y = 6$, actual $w'(6) - b'(6) < 0.44$ by (17) and the certified $f_1(6), w(6)$ values).

```{=latex}
\begingroup\footnotesize\setlength{\tabcolsep}{4pt}
```

| Quantity | Exact hex lower bound | Exact hex upper bound |
|:------------------|:----------------------------------:|:----------------------------------:|
| $a_1$ | `0x1.d46c4f2a5997cp+4` | `0x1.d46c4f2a5fbaap+4` |
| $c_\infty$ | `0x1.62e30d9f07f27p+0` | `0x1.62e30d9f7a911p+0` |
| $f_1(6)$ | `0x1.6554308d25eb4p+0` | `0x1.6554308d954b9p+0` |
| $f_1'(6)$ | `-0x1.8dd2002742574p-9` | `-0x1.8dd200238e715p-9` |
| $\delta f(6)$ | `-0x1.f883fb822bp-12` | `-0x1.f883ecf554p-12` |
| $\delta f'(6)$ | `0x1.3fab9b5ee4b1p-12` | `0x1.3fab9ba0d0ce8p-12` |
| $y_{\mathrm{eq},1}$ | `0x1.6dcb20deaabc5p-4` | `0x1.6dcb20dec7077p-4` |
| $y_{\mathrm{stat}}$ | `0x1.cf6c6285f241bp-3` | `0x1.cf6c6286834dfp-3` |
| $y_{\mathrm{eq},2}$ | `0x1.e257d42f65bcep-1` | `0x1.e257d430ff568p-1` |
| $\lambda_{\mathrm{target}} = 2/5$ | `0x1.9999999999999p-2` | `0x1.999999999999ap-2` |
| $y_1$ | `0x1.cc4aa813600f5p-3` | `0x1.cc4aa8148227cp-3` |
| $y_2$ | `0x1.c876e68ae612dp+0` | `0x1.c876e68bb2dfap+0` |
| $u(6)$ | `0x1.74396654b8a56p-4` | `0x1.7439665c1b2a7p-4` |
| $u'(6)$ | `0x1.45c5571fcbbf9p-3` | `0x1.45c557266a2e3p-3` |
| $w(6)$ | `0x1.c01a4b2a1624ap+0` | `0x1.c01a4b3c14c41p+0` |
| $w(6) - 5/3$ | `0x1.56fa07f6b79fp-4` | `0x1.56fa0916a197p-4` |
| Certified $\mathrm{Lip}_\infty$ upper bound | `0x1.c71c71c71c71cp-5` | `0x1.c71c71c71c71dp-5` |
| Certified $\mathrm{Lip}_{y^2}$ upper bound | `0x1.c71c71c71c71cp-6` | `0x1.c71c71c71c71dp-6` |
| Contact lower bound on $w' - b'$ ($22/45$) | `0x1.f49f49f49f494p-2` | `0x1.f49f49f49f4a4p-2` |

: Lossless IEEE-754 binary64 hexadecimal (`%a`) certificates from `results/cert_O2.txt` underlying Theorem \ref{thm:main} and Table 1.

```{=latex}
\endgroup
```

Figure 3 visualizes the normalized position of all $15$ independent `mpmath` evaluations inside their C99 hex brackets together with the $6/6$ paired negative-control sabotage rejections and verification stack summary.

![Multi-verifier concordance and verification architecture. Left: normalized position $(\mathrm{mpmath} - \mathrm{mid})/\mathrm{rad} \in [-1, +1]$ of all $15$ independent $40$-digit `mpmath` cross-check values inside the C99 outward-rounded IEEE-754 hex brackets (annotated with C99 interval half-widths). Right: summary of the zero-`libm` C99 binary audit, all $6/6$ paired negative-control sabotage rejections, the $40$-digit `mpmath` check, and the $46$-declaration Lean 4.36.0 structural kernel.](figures/fig3_verification_architecture.pdf){width=98%}

<!-- audio-description
Two-panel verification architecture figure. Panel (a) shows 15 horizontal C99 hex intervals normalized to [-1, +1] from a_1 to w(6) - 5/3, with every 40-digit mpmath vermilion diamond sitting cleanly inside [-1, +1] and half-widths printed on the right. Panel (b) displays three bordered summary cards for the C99 directed-rounding binary audit, the 6/6 paired negative-control sabotage suite, and the 40-digit mpmath plus Lean 4.36.0 kernel audits.
-->

The strict agreement across all $15$ intervals in Figure 3 reflects the multi-layered C99 and Lean 4 verification pipeline detailed below.

# Verification architecture, Lean 4 formalization, and trust boundary {#sec.verification}

## Zero-`libm` C99 directed rounding, 3-way parity, and paired sabotage controls {#sec.c99}

The standalone C99 interval certifier (`code/cert_shrinker_s3.c`, `code/pwp68_interval.h`) compiles strictly under `gcc -std=c99 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin`, using zero `<math.h>` or `libm` calls, controlling IEEE-754 rounding via x86-64 `__asm__ volatile` MXCSR instructions (`RC = +inf`, `FTZ = 0`, `DAZ = 0`, representing `[a, b]` as `I { -a, b }`), and formatting printed decimal endpoints with a zero-`libm` exact dyadic-to-outward-decimal routine (`pwp_format_outward_dec`). The error flag `g_pwp_bad` is cleared before setting rounding and checked on every positive, negative, and auxiliary run. Software square root and range-reduced degree-16/17 trigonometric routines (`isqrt`, `isincos`) are implemented from scratch in `code/pwp68_interval.h`.

Three independent audit layers recorded in `results/` confirm deterministic reliability:

1. **Binary instruction and linking audit (`results/binary_audit.txt`):** `objdump -d` and `ldd` confirm `FMA=0`, `hwsqrt=0`, `x87=0`, `libm=0` on both `cert_O0` and `cert_O2`, and `FMA=0`, `hwsqrt=0`, `x87=0` on the UBSan+ASan build `cert_ub` (`-O1 -fsanitize=undefined,address -fno-sanitize-recover=all`).
2. **Full 3-way byte-identical parity (`results/parity_summary.txt`):** `-O0 == -O2 == UBSan+ASan` match with $0$-byte difference on both `--cert` (SHA-256 `d10d60ee...`) and `--sabotage` (SHA-256 `c442f7d5...`), triggering zero UBSan or ASan alerts.
3. **Paired 6-test sabotage suite (`results/sabotage_O2.txt`):** Six negative-control perturbations share a single verified baseline positive control (`CERT_OK`) and confirm `g_pwp_bad = 0` on every positive, negative, and auxiliary run: Test 1 ($\lambda = 0.50 > \lambda_2$, rejected with `CERT_ERR_RICCATI_INIT` and certifying $3$ zeros on $[0, 6.8]$), Test 2 (Riccati constant $C = 14$, rejected with `CERT_ERR_RICCATI_DIFF`), Test 3 (raised barrier threshold $C = 7$, $b(6) = 1.833 > w(6)$, rejected with `CERT_ERR_RICCATI_INIT`), Test 4 (Krawczyk box shifted by $+10^{-4}$ off the root, rejected with `CERT_ERR_KRAWCZYK`), Test 5 (tail Lipschitz bound tested at $Y = 1$ where $2/Y^2 = 2 \ge 1$, rejecting our sufficient contraction bound via `CERT_ERR_TAIL_CONTRACTION` without claiming non-contraction of $T_{c_\infty}$ itself), and Test 6 ($\lambda = 487/1000$, rejected with `CERT_ERR_RICCATI_INIT` for failing the sufficient Riccati condition $w(6) > b(6)$, which alone proves no upper bound on $\lambda_2$). All $6/6$ tests pass.

Beyond the C99 arithmetic layer and $40$-digit `mpmath` cross-check, the algebraic and logical skeleton of the proof is checked in Lean 4.

## Lean 4.36.0 structural formalization and trust boundary {#sec.lean}

The standalone zero-dependency Lean 4.36.0 project (`lean/`, `results/lean_verification.txt`) compiles cleanly (`lake build`), passes `lake env leanchecker HarmonicShrinkerGap` with exit code `0`, and passes `AxiomsCheck.lean` across all $46/46$ public theorem declarations (`0 sorry`, `0 native_decide`, `0 custom axioms`, with $36/46$ axiom-free and $10/46$ depending solely on `propext`):

```text
HarmonicShrinkerGap.OrderedRing (28 foundation theorems):
  add_zero, neg_add, mul_one, right_distrib, mul_zero, zero_mul,
  mul_neg, neg_mul, neg_neg, neg_add_eq, sub_self,
  add_le_add_right, add_lt_add_right, add_le_add, add_nonneg,
  add_pos, add_pos_of_nonneg_of_pos, lt_trans, sub_nonneg_of_le,
  sub_pos_of_lt, le_of_sub_nonneg, lt_of_sub_pos,
  neg_nonneg_of_nonpos, sq_nonneg, ofNat_pos, ofNat_nonneg,
  lt_not_ge, lt_antisymm_false

HarmonicShrinkerGap.RiccatiTail (10 domain theorems):
  ofNat_add, ofNat_mul, ofNat_eq_add, ofNat_eq_mul,
  riccati_diff_margin_identity, riccati_diff_margin_pos,
  riccati_diff_with_cosine_pos, barrier_ge_five_thirds_identity,
  barrier_ge_five_thirds, riccati_first_exit_impossibility

HarmonicShrinkerGap.InfinityChart (4 domain theorems):
  banach_uniqueness, banach_residual_bound,
  infinity_chart_rational_bounds, spec_correction_pi_half_trivial

HarmonicShrinkerGap.SturmAssembly (4 domain theorems):
  origin_majorant_rational_checks, certified_rational_enclosures,
  spectral_gap_from_sturm_and_nonL2, pwp68_spectral_gap_assembly
```

Within this layered trust boundary: Lean 4 formalizes abstract ordered-ring laws (`OrderedRing.lean`), conditional Banach uniqueness and residual algebra (`InfinityChart.lean`), polynomial Riccati margin identities and a conditional first-exit contradiction (`RiccatiTail.lean`), integer comparisons corresponding to rational bounds without reading hex data (`SturmAssembly.lean`), and the conditional assembly theorem `pwp68_spectral_gap_assembly` under assumed Sturm counting, eigenfunction $L^2$ integrability, first-exit, contact-sign, and tail implications (no Krawczyk input, concrete $2/5$ instantiation, ODE proof, or fixed-point existence enters the Lean assembly); the zero-`libm` C99 certifier verifies all finite-domain majorant base cases, Lohner ODE propagation, 2D Krawczyk contraction, equator/stationary/Sturm root isolation, and Riccati endpoint inequality; `check_mpmath.py` runs at $40$-digit working precision from supplied candidate constants with residual and membership gates; `check_outward_decimals.py` verifies strictly outward-rounded decimal containment across all published tables; and the continuum bridges (unitary Liouville equivalence, Weyl limit-point criterion, compact resolvent, Sturm oscillation counting, Banach implicit-function smoothness, and ODE existence/uniqueness) are proved analytically in Sections \ref{sec.origin} through \ref{sec.riccati} and inventoried individually in `PROVENANCE.md`.

# Scope and consequences {#sec.concluding}

Theorem \ref{thm:main} establishes explicit local existence and uniqueness of the first excited corotational harmonic-map shrinker $f_1 : (0, \infty) \to \mathbb{R}$ from $\mathbb{R}^3$ to $S^3$ near $a_1 \approx 29.2764426856$ and $c_\infty \approx 1.3862770571$, certifies its exact two-crossing, single-peak profile topology (confirming $\lambda_1 = -1$ as the exact second eigenvalue), and proves the strict third-eigenvalue lower bound $\lambda_2 > 2/5 = 0.4$ (excluding all neutral and unstable eigenvalues in $(-1, 0.4]$).

Two boundaries delimit the theorem. First, local uniqueness of $(a_1, c_\infty)$ is proved inside the certified Krawczyk neighborhood box around $a_1 \approx 29.27644$ and $c_\infty \approx 1.38628$, rather than as a global classification of all two-crossing shooting parameters across $(0, \infty)$. Second, the spectral gap $\lambda_2 > 0.4$ applies to the radial corotational linearized operator $A$ around $f_1$ in dimension $d = 3$; non-corotational angular harmonics, higher-excited shrinkers ($n \ge 3$), higher space dimensions $d \ge 4$, and nonlinear codimension-two blowup dynamics lie outside the scope of this static spectral theorem.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/harmonic-map-shrinker-r3-s3-spectral-gap (DOI: 10.5281/zenodo.25729836). Running `./verify.sh` (or `make verify`) compiles `-O0`, `-O2`, and UBSan+ASan binaries under `-Werror`, audits zero FMA/hwsqrt/x87/`libm`, verifies 3-way byte-identical parity on `--cert` and `--sabotage` (`6/6`), runs the $40$-digit `mpmath` cross-check (`15/15`) and outward-decimal containment verification (`code/check_outward_decimals.py`), checks Lean 4.36.0 (`lake build`, `leanchecker`, and `46/46` declarations in `AxiomsCheck.lean`), and verifies `results/SHA256SUMS`.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[AKS26]** J. Angerer, S. Kistner, B. Schörkhuber, *Existence of a stable shrinker for the corotational harmonic map heat flow in higher space dimensions*, arXiv:2607.27072 (2026).
- **[BB11]** P. Biernat, P. Bizoń, *Shrinkers, expanders, and the unique continuation beyond generic blowup in the heat flow for harmonic maps between spheres*, Nonlinearity **24** (2011), no. 8, 2211-2228, doi:10.1088/0951-7715/24/8/005, arXiv:1101.0713.
- **[BD18]** P. Biernat, R. Donninger, *Construction of a spectrally stable self-similar blowup solution to the supercritical corotational harmonic map heat flow*, Nonlinearity **31** (2018), no. 8, 3543-3566, doi:10.1088/1361-6544/aabe4c, arXiv:1610.09496.
- **[BDS17]** P. Biernat, R. Donninger, B. Schörkhuber, *Stable self-similar blowup in the supercritical heat flow of harmonic maps*, Calc. Var. Partial Differential Equations **56** (2017), no. 6, doi:10.1007/s00526-017-1256-z, arXiv:1610.09497.
- **[CDG16]** O. Costin, R. Donninger, I. Glogić, *Mode stability of self-similar wave maps in higher dimensions*, Commun. Math. Phys. **351** (2017), no. 3, 959-972, doi:10.1007/s00220-016-2776-7, arXiv:1604.00303.
- **[Fan99]** H. Fan, *Existence of the self-similar solutions in the heat flow of harmonic maps*, Sci. China Ser. A **42** (1999), no. 2, 113-132, doi:10.1007/BF02876563.
- **[GKS24]** I. Glogić, S. Kistner, B. Schörkhuber, *Existence and stability of shrinkers for the harmonic map heat flow in higher dimensions*, Calc. Var. Partial Differential Equations **63** (2024), no. 4, doi:10.1007/s00526-024-02707-7, arXiv:2304.04104.
- **[Loh87]** R. J. Lohner, *Enclosing the solutions of ordinary initial and boundary value problems*, in *Computerarithmetic: Scientific Computation and Programming Languages* (E. Kaucher, U. Kulisch, C. Ullrich, eds.), Teubner, Stuttgart, 1987, pp. 255-286.
- **[Moo66]** R. E. Moore, *Interval Analysis*, Prentice-Hall, Englewood Cliffs, NJ, 1966.
- **[RS78]** M. Reed, B. Simon, *Methods of Modern Mathematical Physics. IV: Analysis of Operators*, Academic Press, New York, 1978.
- **[Tuc11]** W. Tucker, *Validated Numerics: A Short Introduction to Rigorous Computations*, Princeton University Press, Princeton, NJ, 2011.
- **[Wit26]** A. Wittenstein, *Stable blowup for the harmonic map heat flow into perturbed spheres*, arXiv:2608.03332 (2026).
