/-
  AxiomsCheck.lean

  Prints the exact kernel axioms of ALL public theorem declarations in
  HarmonicShrinkerGap to verify zero sorryAx and zero custom axioms.
-/
import HarmonicShrinkerGap

#print axioms HarmonicShrinkerGap.OrderedRing.add_zero
#print axioms HarmonicShrinkerGap.OrderedRing.neg_add
#print axioms HarmonicShrinkerGap.OrderedRing.mul_one
#print axioms HarmonicShrinkerGap.OrderedRing.right_distrib
#print axioms HarmonicShrinkerGap.OrderedRing.mul_zero
#print axioms HarmonicShrinkerGap.OrderedRing.zero_mul
#print axioms HarmonicShrinkerGap.OrderedRing.mul_neg
#print axioms HarmonicShrinkerGap.OrderedRing.neg_mul
#print axioms HarmonicShrinkerGap.OrderedRing.neg_neg
#print axioms HarmonicShrinkerGap.OrderedRing.neg_add_eq
#print axioms HarmonicShrinkerGap.OrderedRing.sub_self
#print axioms HarmonicShrinkerGap.OrderedRing.add_le_add_right
#print axioms HarmonicShrinkerGap.OrderedRing.add_lt_add_right
#print axioms HarmonicShrinkerGap.OrderedRing.add_le_add
#print axioms HarmonicShrinkerGap.OrderedRing.add_nonneg
#print axioms HarmonicShrinkerGap.OrderedRing.add_pos
#print axioms HarmonicShrinkerGap.OrderedRing.add_pos_of_nonneg_of_pos
#print axioms HarmonicShrinkerGap.OrderedRing.lt_trans
#print axioms HarmonicShrinkerGap.OrderedRing.sub_nonneg_of_le
#print axioms HarmonicShrinkerGap.OrderedRing.sub_pos_of_lt
#print axioms HarmonicShrinkerGap.OrderedRing.le_of_sub_nonneg
#print axioms HarmonicShrinkerGap.OrderedRing.lt_of_sub_pos
#print axioms HarmonicShrinkerGap.OrderedRing.neg_nonneg_of_nonpos
#print axioms HarmonicShrinkerGap.OrderedRing.sq_nonneg
#print axioms HarmonicShrinkerGap.OrderedRing.ofNat_pos
#print axioms HarmonicShrinkerGap.OrderedRing.ofNat_nonneg
#print axioms HarmonicShrinkerGap.OrderedRing.lt_not_ge
#print axioms HarmonicShrinkerGap.OrderedRing.lt_antisymm_false

#print axioms HarmonicShrinkerGap.ofNat_add
#print axioms HarmonicShrinkerGap.ofNat_mul
#print axioms HarmonicShrinkerGap.ofNat_eq_add
#print axioms HarmonicShrinkerGap.ofNat_eq_mul
#print axioms HarmonicShrinkerGap.riccati_diff_margin_identity
#print axioms HarmonicShrinkerGap.riccati_diff_margin_pos
#print axioms HarmonicShrinkerGap.riccati_diff_with_cosine_pos
#print axioms HarmonicShrinkerGap.barrier_ge_five_thirds_identity
#print axioms HarmonicShrinkerGap.barrier_ge_five_thirds
#print axioms HarmonicShrinkerGap.riccati_first_exit_impossibility

#print axioms HarmonicShrinkerGap.banach_uniqueness
#print axioms HarmonicShrinkerGap.banach_residual_bound
#print axioms HarmonicShrinkerGap.infinity_chart_rational_bounds
#print axioms HarmonicShrinkerGap.spec_correction_pi_half_trivial

#print axioms HarmonicShrinkerGap.origin_majorant_rational_checks
#print axioms HarmonicShrinkerGap.certified_rational_enclosures
#print axioms HarmonicShrinkerGap.spectral_gap_from_sturm_and_nonL2
#print axioms HarmonicShrinkerGap.pwp68_spectral_gap_assembly
