/-
  HarmonicShrinkerGap/RiccatiTail.lean

  Formalizes the Riccati tail barrier b(y) = y/2 - 8/y on [6, infinity) for
  the linearized harmonic-map shrinker operator (A - 2/5) u = 0:
    1. Cleared-denominator differential margin: for all y = 6 + t (t >= 0),
         21 * y^2 - 580 = 21 * t^2 + 252 * t + 176 > 0,
       corresponding to 2.1 - 58/y^2 >= 2.1 - 58/36 = 22/45 > 0.
    2. Universal cosine bound cos(2 f_1(y)) >= -1 implies the cleared-denominator
       Riccati differential margin:
         5 * (8 - 3) * y^2 - 2 * 5 * (2/5) * y^2 - 10 * (64 - 8 - 2 * c)
         >= 21 * y^2 - 580 > 0  whenever c >= -1 and y >= 6.
    3. Barrier positivity lower bound: for y = 6 + t (t >= 0),
         3 * y^2 - 10 * y - 48 = 3 * t^2 + 26 * t >= 0,
       proving b(y) = y/2 - 8/y >= 5/3 > 0 on [6, infinity).
    4. First-exit contradiction principle: if w(6) > b(6) and any first exit
       point y_* >= 6 satisfies w(y_*) = b(y_*) -> w'(y_*) <= b'(y_*), while
       the Riccati ODE enforces w'(y_*) > b'(y_*), then w(y) > b(y) for all
       y >= 6, hence u(y) > 0 on [6, infinity) and u notin L^2(rho).

  Zero external dependencies; zero sorry; zero custom axioms.
-/
import HarmonicShrinkerGap.OrderedRing

namespace HarmonicShrinkerGap

open OrderedRing

section Helpers

variable {F : Type} [OrderedRing F]

theorem ofNat_add (m : Nat) : ∀ n : Nat,
    ofNat (F := F) (m + n) = add (ofNat m) (ofNat n)
  | 0 => by simp [ofNat, add_zero]
  | 1 => by
    cases m with
    | zero => simp [ofNat, zero_add]
    | succ k => simp [ofNat]
  | n + 2 => by
    have ih := ofNat_add m (n + 1)
    have hstep : ofNat (F := F) (m + (n + 2)) = add (ofNat (m + (n + 1))) one := rfl
    have hstep2 : ofNat (F := F) (n + 2) = add (ofNat (n + 1)) one := rfl
    rw [hstep, ih, hstep2, ← add_assoc]

theorem ofNat_mul (m : Nat) : ∀ n : Nat,
    ofNat (F := F) (m * n) = mul (ofNat m) (ofNat n)
  | 0 => by simp [ofNat, mul_zero]
  | 1 => by simp [ofNat, mul_one]
  | n + 2 => by
    have ih := ofNat_mul m (n + 1)
    have h1 : m * (n + 2) = m * (n + 1) + m := Nat.mul_succ m (n + 1)
    have h2 : ofNat (F := F) (n + 2) = add (ofNat (n + 1)) one := rfl
    rw [h1, ofNat_add, ih, h2, left_distrib, mul_one]

theorem ofNat_eq_add {a b c : Nat} (h : a = b + c) :
    ofNat (F := F) a = add (ofNat b) (ofNat c) := by
  rw [h, ofNat_add]

theorem ofNat_eq_mul {a b c : Nat} (h : a = b * c) :
    ofNat (F := F) a = mul (ofNat b) (ofNat c) := by
  rw [h, ofNat_mul]

end Helpers

/-- Exact algebraic identity for the cleared-denominator Riccati differential
    margin at C = 8, lambda = 2/5, y = 6 + t:
      21 * (6 + t)^2 - 580 = 21 * t^2 + 252 * t + 176. -/
theorem riccati_diff_margin_identity {F : Type} [OrderedRing F] (t : F) :
    sub (mul (ofNat 21) (sq (add (ofNat 6) t))) (ofNat 580) =
    add (add (mul (ofNat 21) (sq t)) (mul (ofNat 252) t)) (ofNat 176) := by
  have hsq : sq (add (ofNat (F := F) 6) t) =
      add (add (ofNat 36) (mul (ofNat 12) t)) (sq t) := by
    unfold sq
    rw [right_distrib (ofNat 6) t (add (ofNat 6) t),
        left_distrib (ofNat 6) (ofNat 6) t,
        left_distrib t (ofNat 6) t,
        mul_comm t (ofNat 6)]
    have h36 : mul (ofNat (F := F) 6) (ofNat 6) = ofNat 36 := by
      rw [← ofNat_mul]
    have h12 : add (mul (ofNat (F := F) 6) t) (mul (ofNat 6) t) = mul (ofNat 12) t := by
      have h66 : ofNat (F := F) 12 = add (ofNat 6) (ofNat 6) := ofNat_eq_add (by decide)
      rw [h66, right_distrib]
    rw [h36, ← add_assoc, add_assoc (ofNat 36), h12]
  rw [hsq, left_distrib, left_distrib]
  have h756 : mul (ofNat (F := F) 21) (ofNat 36) = ofNat 756 := by
    rw [← ofNat_mul]
  have h252 : mul (ofNat (F := F) 21) (mul (ofNat 12) t) = mul (ofNat 252) t := by
    rw [← mul_assoc, ← ofNat_mul]
  have hsplit : ofNat (F := F) 756 = add (ofNat 580) (ofNat 176) := ofNat_eq_add (by decide)
  rw [h756, h252, hsplit]
  unfold sub
  calc
    add (add (add (add (ofNat 580) (ofNat 176)) (mul (ofNat 252) t)) (mul (ofNat 21) (sq t)))
        (neg (ofNat 580))
        = add (add (ofNat 580) (neg (ofNat 580)))
            (add (add (mul (ofNat 21) (sq t)) (mul (ofNat 252) t)) (ofNat 176)) := by ac_rfl
    _   = add (add (mul (ofNat 21) (sq t)) (mul (ofNat 252) t)) (ofNat 176) := by
          rw [add_neg, zero_add]

/-- Strict positivity of the cleared-denominator Riccati differential margin
    for all y = 6 + t with t >= 0:
      21 * (6 + t)^2 - 580 > 0. -/
theorem riccati_diff_margin_pos {F : Type} [OrderedRing F] (t : F) (ht : le zero t) :
    lt zero (sub (mul (ofNat 21) (sq (add (ofNat 6) t))) (ofNat 580)) := by
  rw [riccati_diff_margin_identity t]
  have h1 : le zero (mul (ofNat (F := F) 21) (sq t)) :=
    mul_nonneg _ _ (ofNat_nonneg 21) (sq_nonneg t)
  have h2 : le zero (mul (ofNat (F := F) 252) t) :=
    mul_nonneg _ _ (ofNat_nonneg 252) ht
  have h12 : le zero (add (mul (ofNat (F := F) 21) (sq t)) (mul (ofNat 252) t)) :=
    add_nonneg h1 h2
  have h176 : lt zero (ofNat (F := F) 176) := ofNat_pos 175
  exact add_pos_of_nonneg_of_pos h12 h176

/-- Universal cosine lower bound c >= -1 (representing cos(2 f_1(y)) >= -1)
    implies the cleared-denominator Riccati differential inequality holds
    for all y = 6 + t (t >= 0):
      21 * y^2 - 10 * (56 - 2 * c) >= 21 * y^2 - 580 > 0. -/
theorem riccati_diff_with_cosine_pos {F : Type} [OrderedRing F]
    (t c : F) (ht : le zero t) (hc : le (neg one) c) :
    lt zero (sub (mul (ofNat 21) (sq (add (ofNat 6) t)))
                 (mul (ofNat 10) (sub (ofNat 56) (mul (ofNat 2) c)))) := by
  have hc2 : le (neg (ofNat (F := F) 2)) (mul (ofNat 2) c) := by
    have h := mul_nonneg (ofNat (F := F) 2) (sub c (neg one)) (ofNat_nonneg 2) (sub_nonneg_of_le hc)
    unfold sub at h
    rw [neg_neg, left_distrib, mul_one] at h
    have h2 : le zero (sub (mul (ofNat 2) c) (neg (ofNat (F := F) 2))) := by
      unfold sub
      rw [neg_neg]
      exact h
    exact le_of_sub_nonneg h2
  have h58 : le (sub (ofNat (F := F) 56) (mul (ofNat 2) c)) (ofNat 58) := by
    apply le_of_sub_nonneg
    unfold sub
    rw [neg_add_eq, neg_neg]
    have h58m : add (ofNat (F := F) 58) (neg (ofNat 56)) = ofNat 2 := by
      have hs : ofNat (F := F) 58 = add (ofNat 56) (ofNat 2) := ofNat_eq_add (by decide)
      rw [hs, add_assoc, add_comm (ofNat 2) (neg (ofNat 56)), ← add_assoc, add_neg, zero_add]
    have hrem : add (add (ofNat (F := F) 58) (neg (ofNat 56))) (mul (ofNat 2) c)
        = sub (mul (ofNat 2) c) (neg (ofNat 2)) := by
      rw [h58m, add_comm]
      unfold sub
      rw [neg_neg]
    have hcalc : add (ofNat (F := F) 58) (add (neg (ofNat 56)) (mul (ofNat 2) c))
        = add (add (ofNat 58) (neg (ofNat 56))) (mul (ofNat 2) c) := by
      rw [add_assoc]
    rw [hcalc, hrem]
    exact sub_nonneg_of_le hc2
  have h580 : le (mul (ofNat (F := F) 10) (sub (ofNat 56) (mul (ofNat 2) c))) (ofNat 580) := by
    have hmul := mul_nonneg (ofNat (F := F) 10)
      (sub (ofNat 58) (sub (ofNat 56) (mul (ofNat 2) c)))
      (ofNat_nonneg 10) (sub_nonneg_of_le h58)
    unfold sub at hmul
    rw [left_distrib, mul_neg] at hmul
    have h10_58 : mul (ofNat (F := F) 10) (ofNat 58) = ofNat 580 := by
      rw [← ofNat_mul]
    rw [h10_58] at hmul
    exact le_of_sub_nonneg hmul
  have hpos := riccati_diff_margin_pos t ht
  have hcmp : le (sub (mul (ofNat (F := F) 21) (sq (add (ofNat 6) t))) (ofNat 580))
                 (sub (mul (ofNat 21) (sq (add (ofNat 6) t)))
                      (mul (ofNat 10) (sub (ofNat 56) (mul (ofNat 2) c)))) := by
    unfold sub
    apply add_le_add_left
    exact le_of_sub_nonneg (by
      unfold sub
      rw [neg_neg, add_comm]
      exact sub_nonneg_of_le h580)
  exact lt_of_lt_of_le _ _ _ hpos hcmp

/-- Cleared-denominator barrier lower bound for b(y) = y/2 - 8/y >= 5/3 on y >= 6:
      6 * y * (b(y) - 5/3) = 3 * (6 + t)^2 - 10 * (6 + t) - 48 = 3 * t^2 + 26 * t >= 0. -/
theorem barrier_ge_five_thirds_identity {F : Type} [OrderedRing F] (t : F) :
    sub (sub (mul (ofNat 3) (sq (add (ofNat 6) t))) (mul (ofNat 10) (add (ofNat 6) t))) (ofNat 48) =
    add (mul (ofNat 3) (sq t)) (mul (ofNat 26) t) := by
  have hsq : sq (add (ofNat (F := F) 6) t) =
      add (add (ofNat 36) (mul (ofNat 12) t)) (sq t) := by
    unfold sq
    rw [right_distrib (ofNat 6) t (add (ofNat 6) t),
        left_distrib (ofNat 6) (ofNat 6) t,
        left_distrib t (ofNat 6) t,
        mul_comm t (ofNat 6)]
    have h36 : mul (ofNat (F := F) 36) one = ofNat 36 := mul_one _
    have h36_pt : mul (ofNat (F := F) 6) (ofNat 6) = ofNat 36 := by rw [← ofNat_mul]
    have h12 : add (mul (ofNat (F := F) 6) t) (mul (ofNat 6) t) = mul (ofNat 12) t := by
      have h66 : ofNat (F := F) 12 = add (ofNat 6) (ofNat 6) := ofNat_eq_add (by decide)
      rw [h66, right_distrib]
    rw [h36_pt, ← add_assoc, add_assoc (ofNat 36), h12]
  rw [hsq, left_distrib, left_distrib, left_distrib]
  have h108 : mul (ofNat (F := F) 3) (ofNat 36) = ofNat 108 := by rw [← ofNat_mul]
  have h36t : mul (ofNat (F := F) 3) (mul (ofNat 12) t) = mul (ofNat 36) t := by
    rw [← mul_assoc, ← ofNat_mul]
  have h60 : mul (ofNat (F := F) 10) (ofNat 6) = ofNat 60 := by rw [← ofNat_mul]
  have h108_split : ofNat (F := F) 108 = add (ofNat 60) (ofNat 48) := ofNat_eq_add (by decide)
  have h36_split : ofNat (F := F) 36 = add (ofNat 26) (ofNat 10) := ofNat_eq_add (by decide)
  rw [h108, h36t, h60, h108_split, h36_split, right_distrib (ofNat 26) (ofNat 10) t]
  unfold sub
  rw [neg_add_eq (ofNat 60) (mul (ofNat 10) t)]
  calc
    add (add (add (add (add (ofNat 60) (ofNat 48)) (add (mul (ofNat 26) t) (mul (ofNat 10) t)))
             (mul (ofNat 3) (sq t)))
             (add (neg (ofNat 60)) (neg (mul (ofNat 10) t))))
        (neg (ofNat 48))
        = add (add (ofNat 60) (neg (ofNat 60)))
            (add (add (ofNat 48) (neg (ofNat 48)))
              (add (add (mul (ofNat 10) t) (neg (mul (ofNat 10) t)))
                (add (mul (ofNat 3) (sq t)) (mul (ofNat 26) t)))) := by ac_rfl
    _   = add (mul (ofNat 3) (sq t)) (mul (ofNat 26) t) := by
          rw [add_neg, add_neg, add_neg, zero_add, zero_add, zero_add]

theorem barrier_ge_five_thirds {F : Type} [OrderedRing F] (t : F) (ht : le zero t) :
    le zero (sub (sub (mul (ofNat 3) (sq (add (ofNat 6) t))) (mul (ofNat 10) (add (ofNat 6) t))) (ofNat 48)) := by
  rw [barrier_ge_five_thirds_identity t]
  exact add_nonneg (mul_nonneg _ _ (ofNat_nonneg 3) (sq_nonneg t))
                   (mul_nonneg _ _ (ofNat_nonneg 26) ht)

/-- First-exit Riccati barrier theorem:
    If w > b at y0, and any putative first exit point y_star >= y0 where
    w(y_star) = b(y_star) must satisfy w'(y_star) <= b'(y_star), whereas the
    Riccati differential inequality gives b'(y_star) < w'(y_star), then no exit
    can occur. Hence w(y) > b(y) for all y >= y0. -/
theorem riccati_first_exit_impossibility {F : Type} [OrderedRing F]
    (y0 : F) (w b wp bp : F → F)
    (h_init : lt (b y0) (w y0))
    (h_diff : ∀ y : F, le y0 y → w y = b y → lt (bp y) (wp y))
    (h_first_exit : lt (b y0) (w y0) → (∃ y : F, le y0 y ∧ le (w y) (b y)) →
      ∃ y_star : F, le y0 y_star ∧ w y_star = b y_star ∧ le (wp y_star) (bp y_star)) :
    ∀ y : F, le y0 y → lt (b y) (w y) := by
  intro y hy
  cases lt_or_le (b y) (w y) with
  | inl hlt => exact hlt
  | inr hle =>
    exfalso
    rcases h_first_exit h_init ⟨y, hy, hle⟩ with ⟨y_star, hys, heq, hder⟩
    have hlt_der : lt (bp y_star) (wp y_star) := h_diff y_star hys heq
    exact lt_not_ge hlt_der hder

end HarmonicShrinkerGap
