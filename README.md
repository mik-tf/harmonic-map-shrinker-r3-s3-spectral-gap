# First Excited Corotational Harmonic-Map Shrinker R^3 -> S^3: Rigorous Spectral Gap lambda_2 > 0.4

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-28. (DOI: [10.5281/zenodo.25729836](https://doi.org/10.5281/zenodo.25729836))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25729836.svg)](https://doi.org/10.5281/zenodo.25729836)

This repository contains the manuscript, companion introduction, Okabe-Ito publication figures, standalone zero-`libm` strict-C99 interval certifier, 40-digit `mpmath` cross-check, and standalone Lean 4.36.0 formalization proving explicit local existence, uniqueness, profile topology, and the strict spectral gap `lambda_2 > 2/5 = 0.4` for the linearized operator around the first excited corotational harmonic-map heat-flow shrinker `f_1 : (0, infinity) -> R` from `R^3` to `S^3`.

## Main results

- **Infinity contraction chart at `Y_m = 6`:** Exact tail operator `T_{c_inf}` contracts on `C_b([6, infinity))` with `Lip_inf <= 2/36 = 1/18 < 1` and weighted `Lip_{y^2} <= 1/36 < 1`, excluding `c_inf = pi/2`.
- **Certified local identification and topology:** 2D interval Krawczyk certification at `Y_m = 6` encloses `a_1 in [29.276442685536935, 29.276442685626229]` and `c_inf in [1.3862770570048696, 1.3862770571091157]` uniquely in the candidate box, with exactly `2` simple equator crossings (`y_eq1 ~ 0.089305`, `y_eq2 ~ 0.942076`) and `1` simple stationary point (`y_stat ~ 0.226281`), confirming `lambda_1 = -1` as the exact second eigenvalue.
- **Exact Sturm zero count and Riccati tail barrier (`lambda_2 > 0.4`):** For `(A - 2/5) u = 0` (enclosing `2/5` in `[0x1.9999999999999p-2, 0x1.999999999999ap-2]`), origin majorants prove `u(y) >= (14/15) y > 0` on `(0, 0.002]`, Lohner integration certifies exactly `2` simple interior zeros `y_1 ~ 0.224752` and `y_2 ~ 1.783064` on `(0, 6]` with `w(6) - 5/3 in [0.083734541996342448, 0.083734546186041703] > 0`, and the Riccati barrier `b(y) = y/2 - 8/y` satisfies `w' - b' >= 22/45 > 0` at any hypothetical crossing `w = b` on `[6, infinity)`, proving `u > 0` on `[6, infinity)` and `u notin L^2(rho)`, hence `lambda_2 > 0.4` strictly.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `harmonic-map-shrinker-r3-s3-spectral-gap.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | plain-language companion introduction |
| `code/` | standalone zero-`libm` strict-C99 MXCSR interval certifier (`cert_shrinker_s3.c`, `pwp68_interval.h`) and 40-digit `mpmath` cross-check (`check_mpmath.py`) |
| `lean/` | standalone Lean 4.36.0 structural formalization (`OrderedRing`, `RiccatiTail`, `InfinityChart`, `SturmAssembly`, `AxiomsCheck` covering 46 public theorems) |
| `figures/` | three Okabe-Ito publication figures (PDF and PNG) and `make_figures.py` |
| `results/` | archived `%a` certificates (`cert_O2.txt`), binary/parity/sabotage audits, `mpmath` and Lean verification logs, and `SHA256SUMS` |
| `PROVENANCE.md` | authorship, verification receipts, and unformalized-prose lemma inventory |
| `verify.sh`, `Makefile` | end-to-end build, audit, parity, sabotage, `mpmath`, and Lean 4 replay scripts |

## Verification

```text
./verify.sh
```

Or via `Makefile`:

```text
make build audit    # build -O0/-O2/UBSan+ASan and verify 0 FMA/hwsqrt/x87/libm
make parity         # verify byte-identical -O0 == -O2 == UBSan+ASan (--cert & --sabotage)
make sabotage       # run paired 6/6 negative-control rejection suite
make verify-mpmath  # run 40-digit mpmath cross-check (15/15 inside C99 hex brackets)
make verify-lean    # run Lean 4.36.0 build, leanchecker, and 46/46 #print axioms
make figures        # regenerate Okabe-Ito PDF and PNG figures
make check-sums     # verify SHA-256 checksums in results/SHA256SUMS
```

## Cite as

Michaël Perreault, *Certified Local Identification and Spectral Gap Above 0.4 for the First Excited Corotational Harmonic-Map Shrinker into the 3-Sphere*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The manuscripts, archived certificates, and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The C99 code, Python scripts, and Lean 4 formalization are licensed under the MIT License (`LICENSE`).
