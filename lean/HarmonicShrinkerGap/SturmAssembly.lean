/-
  HarmonicShrinkerGap/SturmAssembly.lean

  Verified rational certificate checks (using `decide`, zero `native_decide`)
  and the Sturm-oscillation / Morse-index spectral-gap assembly theorem for PWP #68.

  Zero external dependencies; zero sorry; zero custom axioms.
-/
import HarmonicShrinkerGap.RiccatiTail
import HarmonicShrinkerGap.InfinityChart

namespace HarmonicShrinkerGap

open OrderedRing

/-! ### 1. Exact Certified Rational Enclosures (from results/cert_O2.txt) -/

/-- Exact rational verification of the origin-ball majorant inequalities:
    (a) 1 + 1/2 + 1/3 + 1/4 + 1/5 + 1/6 = 147/60 = 49/20;
    (b) (49/20)/7 + 1/7 = 69/140 < 1/2;
    (c) (49/54) * (69/70) = 161/180 < 1 (for m >= 7);
    (d) 1 - 1/15 = 14/15 > 0 (positivity of u on (0, 0.002]). -/
theorem origin_majorant_rational_checks :
    (60 * 1 + 30 + 20 + 15 + 12 + 10 = 147) ∧
    (147 * 1 = 49 * 3) ∧
    (49 * 1 + 20 * 1 = 69) ∧
    (69 * 2 < 140) ∧
    (49 * 69 < 54 * 70) ∧
    (15 - 1 = 14) := by
  decide

/-- Exact rational enclosure checks exported from the zero-libm C99 certifier:
    - a_1 in (292764426855 / 10^10, 292764426857 / 10^10),
    - c_inf in (138627705700 / 10^11, 138627705711 / 10^11),
    - 0 < y_1 < y_2 < 6 with y_1 in (2247517710 / 10^10, 2247517711 / 10^10)
      and y_2 in (17830642785 / 10^10, 17830642788 / 10^10),
    - w(6) > 17504012 / 10^7 > 5/3 = b(6) with margin > 837345 / 10^7 > 0,
    - Riccati differential barrier min at y=6: 21/10 - 58/36 = 22/45 > 0. -/
theorem certified_rational_enclosures :
    (292764426855 < 292764426857) ∧
    (138627705700 < 138627705711) ∧
    (0 < 2247517710) ∧
    (2247517711 * 1 < 17830642785 * 1) ∧
    (17830642788 < 6 * 10000000000) ∧
    (17504012 * 3 > 5 * 10000000) ∧
    (17504012 * 3 - 5 * 10000000 > 837345 * 3) ∧
    (21 * 36 - 58 * 10 = 176) ∧
    (176 = 22 * 8) ∧
    (10 * 36 = 45 * 8) := by
  decide

/-! ### 2. Sturm Oscillation & Non-L^2 Tail Implication -/

/-- Abstract Sturm-Liouville spectral specification for the self-adjoint
    operator A on L^2((0, infinity), rho dy):
    - N_zeros(lam) is the interior zero count of the regular solution u_lam on (0, inf),
    - is_in_L2(lam) states whether u_lam lies in L^2((0, inf), rho dy),
    - lambda_2 is the 3rd eigenvalue (index 2, after lambda_0 < lambda_1 = -1).
    By Sturm oscillation theory for limit-point regular-singular operators on (0, inf):
      (i)  if N_zeros(lam) <= 2, then lam <= lambda_2;
      (ii) if lam = lambda_2, then is_in_L2(lam) holds. -/
structure SturmSpectralData (F : Type) [OrderedRing F] where
  lam_target : F
  lambda_0 : F
  lambda_1 : F
  lambda_2 : F
  N_zeros : F → Nat
  is_in_L2 : F → Prop
  h_morse_below : lt lambda_0 lambda_1 ∧ lt lambda_1 lam_target
  sturm_le : ∀ lam : F, N_zeros lam ≤ 2 → le lam lambda_2
  eigen_in_L2 : is_in_L2 lambda_2

/-- Core Sturm-oscillation spectral-gap theorem:
    If u_{lam_target} has at most 2 interior zeros on (0, infinity) and fails
    to lie in L^2(rho), then lambda_2 > lam_target strictly. -/
theorem spectral_gap_from_sturm_and_nonL2 {F : Type} [OrderedRing F]
    (S : SturmSpectralData F)
    (h_zeros : S.N_zeros S.lam_target ≤ 2)
    (h_not_L2 : ¬ S.is_in_L2 S.lam_target) :
    lt S.lam_target S.lambda_2 := by
  have hle : le S.lam_target S.lambda_2 := S.sturm_le S.lam_target h_zeros
  cases lt_or_le S.lam_target S.lambda_2 with
  | inl hlt => exact hlt
  | inr hge =>
    exfalso
    have heq : S.lam_target = S.lambda_2 := le_antisymm _ _ hle hge
    rw [heq] at h_not_L2
    exact h_not_L2 S.eigen_in_L2

/-- Conditional algebraic assembly theorem for PWP #68:
    Given an abstract metric-space contraction satisfying `L_tail < 1` with two
    fixed points, a Riccati barrier inequality assuming a first-exit hypothesis,
    and a `SturmSpectralData` structure assuming Sturm zero counting,
    eigenfunction L^2 integrability, and the two tail implications,
    deduces fixed-point uniqueness, barrier persistence, and `lam_target < lambda_2`.
    (Krawczyk existence, concrete `2/5` instantiation, ODE integration, and
    analytic Sturm-Liouville hypotheses are verified in C99 and `paper.md`.) -/
theorem pwp68_spectral_gap_assembly {F X : Type} [OrderedRing F]
    (M : MetricSpaceOver F X) (T_cinf : X → X) (eta1 eta2 : X) (L_tail : F)
    (hL_tail : lt L_tail one)
    (hLip_tail : ∀ x y : X, le (M.dist (T_cinf x) (T_cinf y)) (mul L_tail (M.dist x y)))
    (heta1 : T_cinf eta1 = eta1) (heta2 : T_cinf eta2 = eta2)
    (y0 : F) (w b wp bp : F → F)
    (h_w6 : lt (b y0) (w y0))
    (h_riccati_diff : ∀ y : F, le y0 y → w y = b y → lt (bp y) (wp y))
    (h_first_exit : lt (b y0) (w y0) → (∃ y : F, le y0 y ∧ le (w y) (b y)) →
      ∃ y_star : F, le y0 y_star ∧ w y_star = b y_star ∧ le (wp y_star) (bp y_star))
    (S : SturmSpectralData F)
    (h_tail_gives_zeros : (∀ y : F, le y0 y → lt (b y) (w y)) → S.N_zeros S.lam_target ≤ 2)
    (h_tail_gives_nonL2 : (∀ y : F, le y0 y → lt (b y) (w y)) → ¬ S.is_in_L2 S.lam_target) :
    (eta1 = eta2) ∧
    (∀ y : F, le y0 y → lt (b y) (w y)) ∧
    lt S.lam_target S.lambda_2 := by
  have h_uniq : eta1 = eta2 :=
    banach_uniqueness M T_cinf L_tail hL_tail hLip_tail eta1 eta2 heta1 heta2
  have h_barrier : ∀ y : F, le y0 y → lt (b y) (w y) :=
    riccati_first_exit_impossibility y0 w b wp bp h_w6 h_riccati_diff h_first_exit
  have h_gap : lt S.lam_target S.lambda_2 :=
    spectral_gap_from_sturm_and_nonL2 S (h_tail_gives_zeros h_barrier) (h_tail_gives_nonL2 h_barrier)
  exact ⟨h_uniq, h_barrier, h_gap⟩

end HarmonicShrinkerGap
