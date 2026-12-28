/-
  HarmonicShrinkerGap/OrderedRing.lean

  Self-contained ordered commutative ring foundation (zero external imports,
  valid for R and Q) for the PWP #68 Lean 4 formalization.

  Zero external dependencies; zero sorry; zero custom axioms.
-/

namespace HarmonicShrinkerGap

class OrderedRing (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  lt : F → F → Prop
  le : F → F → Prop
  add_comm : ∀ a b : F, add a b = add b a
  add_assoc : ∀ a b c : F, add (add a b) c = add a (add b c)
  zero_add : ∀ a : F, add zero a = a
  add_neg : ∀ a : F, add a (neg a) = zero
  mul_comm : ∀ a b : F, mul a b = mul b a
  mul_assoc : ∀ a b c : F, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a : F, mul one a = a
  left_distrib : ∀ a b c : F, mul a (add b c) = add (mul a b) (mul a c)
  le_refl : ∀ a : F, le a a
  le_antisymm : ∀ a b : F, le a b → le b a → a = b
  le_trans : ∀ a b c : F, le a b → le b c → le a c
  lt_of_le_of_lt : ∀ a b c : F, le a b → lt b c → lt a c
  lt_of_lt_of_le : ∀ a b c : F, lt a b → le b c → lt a c
  le_of_lt : ∀ a b : F, lt a b → le a b
  lt_irrefl : ∀ a : F, ¬ lt a a
  lt_or_le : ∀ a b : F, lt a b ∨ le b a
  add_le_add_left : ∀ a b c : F, le a b → le (add c a) (add c b)
  add_lt_add_left : ∀ a b c : F, lt a b → lt (add c a) (add c b)
  mul_nonneg : ∀ a b : F, le zero a → le zero b → le zero (mul a b)
  mul_pos : ∀ a b : F, lt zero a → lt zero b → lt zero (mul a b)
  zero_lt_one : lt zero one

namespace OrderedRing

variable {F : Type} [OrderedRing F]

def sub (a b : F) : F := add a (neg b)
def sq (a : F) : F := mul a a

def ofNat : Nat → F
  | 0 => zero
  | 1 => one
  | n + 1 => add (ofNat n) one

theorem add_zero (a : F) : add a zero = a := by
  rw [add_comm, zero_add]

theorem neg_add (a : F) : add (neg a) a = zero := by
  rw [add_comm, add_neg]

theorem mul_one (a : F) : mul a one = a := by
  rw [mul_comm, one_mul]

theorem right_distrib (a b c : F) : mul (add a b) c = add (mul a c) (mul b c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem mul_zero (a : F) : mul a zero = zero := by
  have h : add (mul a zero) (mul a zero) = add (mul a zero) zero := by
    rw [← left_distrib, zero_add, add_zero]
  have h2 := congrArg (fun x => add (neg (mul a zero)) x) h
  rw [← add_assoc, neg_add, zero_add, ← add_assoc, neg_add, zero_add] at h2
  exact h2

theorem zero_mul (a : F) : mul zero a = zero := by
  rw [mul_comm, mul_zero]

theorem mul_neg (a b : F) : mul a (neg b) = neg (mul a b) := by
  have h : add (mul a b) (mul a (neg b)) = zero := by
    rw [← left_distrib, add_neg, mul_zero]
  have h2 := congrArg (fun x => add (neg (mul a b)) x) h
  rw [← add_assoc, neg_add, zero_add, add_zero] at h2
  exact h2

theorem neg_mul (a b : F) : mul (neg a) b = neg (mul a b) := by
  rw [mul_comm, mul_neg, mul_comm]

theorem neg_neg (a : F) : neg (neg a) = a := by
  have h : add (neg a) (neg (neg a)) = add (neg a) a := by
    rw [add_neg, neg_add]
  have h2 := congrArg (fun x => add a x) h
  rw [← add_assoc, add_neg, zero_add, ← add_assoc, add_neg, zero_add] at h2
  exact h2

theorem neg_add_eq (a b : F) : neg (add a b) = add (neg a) (neg b) := by
  have h : add (add a b) (add (neg a) (neg b)) = zero := by
    calc
      add (add a b) (add (neg a) (neg b))
          = add a (add b (add (neg a) (neg b))) := by rw [add_assoc]
      _   = add a (add (neg a) (add b (neg b))) := by
              rw [← add_assoc b (neg a) (neg b), add_comm b (neg a), add_assoc]
      _   = add (add a (neg a)) (add b (neg b)) := by rw [← add_assoc]
      _   = zero := by rw [add_neg, add_neg, zero_add]
  have h2 := congrArg (fun x => add (neg (add a b)) x) h
  rw [← add_assoc, neg_add, zero_add, add_zero] at h2
  exact h2.symm

theorem sub_self (a : F) : sub a a = zero := add_neg a

theorem add_le_add_right {a b : F} (c : F) (h : le a b) : le (add a c) (add b c) := by
  rw [add_comm a c, add_comm b c]
  exact add_le_add_left a b c h

theorem add_lt_add_right {a b : F} (c : F) (h : lt a b) : lt (add a c) (add b c) := by
  rw [add_comm a c, add_comm b c]
  exact add_lt_add_left a b c h

theorem add_le_add {a b c d : F} (h1 : le a b) (h2 : le c d) : le (add a c) (add b d) :=
  le_trans _ _ _ (add_le_add_right c h1) (add_le_add_left c d b h2)

theorem add_nonneg {a b : F} (ha : le zero a) (hb : le zero b) : le zero (add a b) := by
  have h := add_le_add ha hb
  rw [zero_add] at h
  exact h

theorem add_pos {a b : F} (ha : lt zero a) (hb : lt zero b) : lt zero (add a b) := by
  have h1 : lt (add zero zero) (add a zero) := add_lt_add_right zero ha
  have h2 : lt (add a zero) (add a b) := add_lt_add_left zero b a hb
  rw [zero_add] at h1
  exact lt_of_lt_of_le _ _ _ h1 (le_of_lt _ _ h2)

theorem add_pos_of_nonneg_of_pos {a b : F} (ha : le zero a) (hb : lt zero b) :
    lt zero (add a b) := by
  have h1 : le (add zero zero) (add a zero) := add_le_add_right zero ha
  have h2 : lt (add a zero) (add a b) := add_lt_add_left zero b a hb
  rw [zero_add] at h1
  exact lt_of_le_of_lt _ _ _ h1 h2

theorem lt_trans {a b c : F} (h1 : lt a b) (h2 : lt b c) : lt a c :=
  lt_of_lt_of_le a b c h1 (le_of_lt b c h2)

theorem sub_nonneg_of_le {a b : F} (h : le b a) : le zero (sub a b) := by
  have h2 := add_le_add_right (neg b) h
  rw [add_neg] at h2
  exact h2

theorem sub_pos_of_lt {a b : F} (h : lt b a) : lt zero (sub a b) := by
  have h2 := add_lt_add_right (neg b) h
  rw [add_neg] at h2
  exact h2

theorem le_of_sub_nonneg {a b : F} (h : le zero (sub a b)) : le b a := by
  have h2 := add_le_add_right b h
  rw [zero_add] at h2
  have h3 : add (sub a b) b = a := by
    unfold sub
    rw [add_assoc, neg_add, add_zero]
  rw [h3] at h2
  exact h2

theorem lt_of_sub_pos {a b : F} (h : lt zero (sub a b)) : lt b a := by
  have h2 := add_lt_add_right b h
  rw [zero_add] at h2
  have h3 : add (sub a b) b = a := by
    unfold sub
    rw [add_assoc, neg_add, add_zero]
  rw [h3] at h2
  exact h2

theorem neg_nonneg_of_nonpos {a : F} (h : le a zero) : le zero (neg a) := by
  have h2 := add_le_add_right (neg a) h
  rw [zero_add, add_neg] at h2
  exact h2

theorem sq_nonneg (a : F) : le zero (sq a) := by
  cases lt_or_le zero a with
  | inl hpos => exact le_of_lt _ _ (mul_pos a a hpos hpos)
  | inr hle =>
    have hneg : le zero (neg a) := neg_nonneg_of_nonpos hle
    have hmul : le zero (mul (neg a) (neg a)) := mul_nonneg (neg a) (neg a) hneg hneg
    have hsq : mul (neg a) (neg a) = sq a := by
      unfold sq
      rw [neg_mul, mul_neg, neg_neg]
    rw [hsq] at hmul
    exact hmul

theorem ofNat_pos : ∀ n : Nat, lt zero (ofNat (F := F) (n + 1))
  | 0 => zero_lt_one
  | n + 1 => add_pos (ofNat_pos n) zero_lt_one

theorem ofNat_nonneg (n : Nat) : le zero (ofNat (F := F) n) := by
  cases n with
  | zero => exact le_refl zero
  | succ k => exact le_of_lt _ _ (ofNat_pos k)

theorem lt_not_ge {a b : F} (hlt : lt a b) (hle : le b a) : False :=
  lt_irrefl a (lt_of_lt_of_le a b a hlt hle)

theorem lt_antisymm_false {a b : F} (h1 : lt a b) (h2 : lt b a) : False :=
  lt_not_ge h1 (le_of_lt b a h2)

instance instAssocAdd : Std.Associative (add (F := F)) := ⟨add_assoc⟩
instance instCommAdd : Std.Commutative (add (F := F)) := ⟨add_comm⟩
instance instAssocMul : Std.Associative (mul (F := F)) := ⟨mul_assoc⟩
instance instCommMul : Std.Commutative (mul (F := F)) := ⟨mul_comm⟩

end OrderedRing

end HarmonicShrinkerGap
