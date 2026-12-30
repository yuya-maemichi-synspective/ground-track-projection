/-
mercator-limit.md §4, the lemma on the second derivatives of the finite sum with two band points and two cap
coefficients for `77/100 ≤ s ≤ 779/1000`: the constants 49 and 740.  The statement is the second case of
`smt/attainment_two_cap_779.smt2`; its first case is that of `smt/attainment_three_band_779.smt2`, proved by
`attainment_track_779` of `AttainmentConstants.lean`.
-/
import AttainmentConstants

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- the sum of the inverse squares to 40 is below 1621/1000 -/
theorem z40_lt_1621 : (z40 : K) < 1621/1000 := by unfold z40; norm_num

theorem attainment_two_cap_779 (ip a b t1 t2 th : K) (hip1 : 20/63 < ip) (hip2 : ip < 50/157) (ha0 : 0 < a)
    (ha1 : a < 7975/10000) (hb1 : b < 306/100) (ht10 : 0 ≤ t1) (ht11 : t1 < 255/100)
    (ht20 : 0 ≤ t2) (ht21 : t2 < 101/10) (hth0 : 0 ≤ th) (hth1 : th ≤ 779/1000) :
    40*(5/4)*a*a + (b + 2*a*ip)*h40 < 472/10 ∧
    a*a/8 < 8/100 ∧
    2*(76/100)*(b/4) < 117/100 ∧
    152/100*a*ip < 39/100 ∧
    40*(5/4)*a*a + (b + 2*a*ip)*h40 + a*a/8 + 2*(76/100)*(b/4) + 152/100*a*ip < 49 ∧
    (2*12*12 + 8*344)/8*(z40 : K) < 616 ∧
    2/4*2*t1 + th*t1 < 46/10 ∧
    2/4*2*t2 + t1*t1 + th*t2 < 245/10 ∧
    (2 : K)*(46/10)*(46/10) + 2*(152/100)*(245/10) < 117 ∧
    2*(2/4*2*t1 + th*t1)*(2/4*2*t1 + th*t1) + 2*(152/100)*(2/4*2*t2 + t1*t1 + th*t2) < 117 ∧
    (616 : K) + 117 ≤ 740 := by
  have hh := h40_lt (K := K)
  have hh0 := h40_pos (K := K)
  have hz := z40_lt_1621 (K := K)
  have aa : a*a < 7975/10000*(7975/10000) := mul_self_lt_mul_self ha0.le ha1
  have aip : a*ip < 7975/10000*(50/157) := mul_lt_mul ha1 hip2.le (by linarith) (by norm_num)
  have aip0 : 0 < a*ip := mul_pos ha0 (by linarith)
  have bh : (b + 2*a*ip)*h40 ≤ (306/100 + 2*(7975/10000*(50/157)))*(43/10) :=
    mul_le_mul (by linarith) hh.le hh0.le (by norm_num)
  have c1 : 40*(5/4)*a*a + (b + 2*a*ip)*h40 < 472/10 := by
    norm_num at aa bh ⊢; linarith
  have c2 : a*a/8 < 8/100 := by norm_num at aa ⊢; linarith
  have c4 : 152/100*a*ip < 39/100 := by norm_num at aip ⊢; linarith
  have tt : t1*t1 ≤ 255/100*(255/100) := mul_self_le_mul_self ht10 ht11.le
  have tht1 : th*t1 ≤ 779/1000*(255/100) := mul_le_mul hth1 ht11.le ht10 (by norm_num)
  have tht2 : th*t2 ≤ 779/1000*(101/10) := mul_le_mul hth1 ht21.le ht20 (by norm_num)
  have f1 : 2/4*2*t1 + th*t1 < 46/10 := by norm_num at tht1 ⊢; linarith
  have f10 : 0 ≤ 2/4*2*t1 + th*t1 := by
    have := mul_nonneg hth0 ht10
    linarith
  have f2 : 2/4*2*t2 + t1*t1 + th*t2 < 245/10 := by norm_num at tt tht2 ⊢; linarith
  have f1sq : (2/4*2*t1 + th*t1)*(2/4*2*t1 + th*t1) ≤ 46/10*(46/10) := mul_self_le_mul_self f10 f1.le
  refine ⟨c1, c2, by linarith, c4, by linarith, by linarith, f1, f2, by norm_num, ?_, by norm_num⟩
  norm_num at f1sq ⊢
  linarith

#print axioms attainment_two_cap_779
