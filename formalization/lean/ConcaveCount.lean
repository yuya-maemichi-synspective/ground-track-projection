/-
kernel-diagonal.md §7, the count of the stationary points, as a statement on a strictly concave function.

For `f` continuous and strictly concave on `[0, b]` with `f 0 = 0`, `f b < 0` and right derivative `a` at `0`:
if `a ≤ 0` then `f < 0` on `(0, b]`; if `a > 0` then `f` has exactly one zero `z` in `(0, b)`, is positive before
it and negative after it, and its derivative at `z` is negative.  In the note `f` is the slope `S_s` in the phase,
`b = π/2`, and `a = s κ(ι)/4`.
-/
import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.Convex.Slope
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Topology.Order.IntermediateValue

open Set Filter Topology

variable {f : ℝ → ℝ} {a b : ℝ}

/-- a strictly concave function vanishing at `0` lies strictly above its chords from the origin -/
theorem chord_lt (hf : StrictConcaveOn ℝ (Icc 0 b) f) (h0 : f 0 = 0) {x y : ℝ} (hx : 0 < x) (hxy : x < y)
    (hy : y ≤ b) : x / y * f y < f x := by
  have hy0 : 0 < y := hx.trans hxy
  have hlt : x / y < 1 := (div_lt_one hy0).mpr hxy
  have h := hf.2 (show (0:ℝ) ∈ Icc 0 b from ⟨le_rfl, hy0.le.trans hy⟩) (show y ∈ Icc 0 b from ⟨hy0.le, hy⟩) hy0.ne
    (sub_pos.mpr hlt) (div_pos hx hy0) (show 1 - x / y + x / y = 1 by ring)
  simp only [smul_eq_mul, h0, mul_zero, zero_add] at h
  have e : x / y * y = x := div_mul_cancel₀ x hy0.ne'
  rwa [e] at h

/-- the slope from the origin, `f x / x`, is strictly decreasing on `(0, b]` -/
theorem slope_from_zero_anti (hf : StrictConcaveOn ℝ (Icc 0 b) f) (h0 : f 0 = 0) {x y : ℝ} (hx : 0 < x)
    (hxy : x < y) (hy : y ≤ b) : f y / y < f x / x := by
  have hy0 : 0 < y := hx.trans hxy
  have c := chord_lt hf h0 hx hxy hy
  have h1 : x / y * f y * y < f x * y := mul_lt_mul_of_pos_right c hy0
  have e : x / y * f y * y = f y * x := by field_simp
  rw [e] at h1
  exact (div_lt_div_iff₀ hy0 hx).mpr h1

/-- after a point of `(0, b]` where `f ≤ 0`, `f` is negative -/
theorem neg_after (hf : StrictConcaveOn ℝ (Icc 0 b) f) (h0 : f 0 = 0) {z x : ℝ} (hz : 0 < z) (hzx : z < x)
    (hx : x ≤ b) (hfz : f z ≤ 0) : f x < 0 := by
  have h := slope_from_zero_anti hf h0 hz hzx hx
  have h2 : f z / z ≤ 0 := div_nonpos_of_nonpos_of_nonneg hfz hz.le
  have h3 : f x / x < 0 := lt_of_lt_of_le h h2
  have hx0 : 0 < x := hz.trans hzx
  by_contra hc
  exact absurd h3 (not_lt.mpr (div_nonneg (not_lt.mp hc) hx0.le))

/-- before a point of `(0, b]` where `f ≥ 0`, `f` is positive -/
theorem pos_before (hf : StrictConcaveOn ℝ (Icc 0 b) f) (h0 : f 0 = 0) {x z : ℝ} (hx : 0 < x) (hxz : x < z)
    (hz : z ≤ b) (hfz : 0 ≤ f z) : 0 < f x := by
  have h := slope_from_zero_anti hf h0 hx hxz hz
  have hz0 : 0 < z := hx.trans hxz
  have h2 : 0 ≤ f z / z := div_nonneg hfz hz0.le
  have h3 : 0 < f x / x := lt_of_le_of_lt h2 h
  by_contra hc
  exact absurd h3 (not_lt.mpr (div_nonpos_of_nonpos_of_nonneg (not_lt.mp hc) hx.le))

/-- if `f ≥ 0` somewhere on `(0, b]`, the right derivative at `0` is positive -/
theorem deriv_pos_of_nonneg_value (hf : StrictConcaveOn ℝ (Icc 0 b) f) (h0 : f 0 = 0)
    (hd : HasDerivWithinAt f a (Ioi 0) 0) {y : ℝ} (hy0 : 0 < y) (hy : y ≤ b) (hfy : 0 ≤ f y) : 0 < a := by
  have hx0 : 0 < y / 2 := by positivity
  have hx0y : y / 2 < y := by linarith
  have hc : 0 < f (y / 2) / (y / 2) :=
    div_pos (pos_before hf h0 hx0 hx0y hy hfy) hx0
  have ht : Tendsto (slope f 0) (𝓝[>] 0) (𝓝 a) :=
    (hasDerivWithinAt_iff_tendsto_slope' (by simp)).mp hd
  have hev : ∀ᶠ x in 𝓝[>] (0 : ℝ), f (y / 2) / (y / 2) ≤ slope f 0 x := by
    filter_upwards [Ioo_mem_nhdsGT hx0] with x hxm
    rw [slope_def_field, h0, sub_zero, sub_zero]
    exact (slope_from_zero_anti hf h0 hxm.1 hxm.2 (by linarith)).le
  exact lt_of_lt_of_le hc (ge_of_tendsto ht hev)

/-- if the right derivative at `0` is positive, `f` is positive somewhere on `(0, b)` -/
theorem exists_pos_of_deriv_pos (hb : 0 < b) (h0 : f 0 = 0) (hd : HasDerivWithinAt f a (Ioi 0) 0)
    (ha : 0 < a) : ∃ x ∈ Ioo 0 b, 0 < f x := by
  have ht : Tendsto (slope f 0) (𝓝[>] 0) (𝓝 a) :=
    (hasDerivWithinAt_iff_tendsto_slope' (by simp)).mp hd
  have h1 : ∀ᶠ x in 𝓝[>] (0 : ℝ), 0 < slope f 0 x := (tendsto_order.1 ht).1 0 ha
  have h2 : ∀ᶠ x in 𝓝[>] (0 : ℝ), x ∈ Ioo 0 b := Ioo_mem_nhdsGT hb
  obtain ⟨x, hx1, hx2⟩ := (h1.and h2).exists
  rw [slope_def_field, h0, sub_zero, sub_zero] at hx1
  refine ⟨x, hx2, ?_⟩
  by_contra hc
  exact absurd hx1 (not_lt.mpr (div_nonpos_of_nonpos_of_nonneg (not_lt.mp hc) hx2.1.le))

/-- **No zero when the slope at the origin is not positive.** -/
theorem neg_of_deriv_nonpos (hf : StrictConcaveOn ℝ (Icc 0 b) f) (h0 : f 0 = 0)
    (hd : HasDerivWithinAt f a (Ioi 0) 0) (ha : a ≤ 0) : ∀ x ∈ Ioc 0 b, f x < 0 := by
  intro x hx
  by_contra hc
  exact absurd (deriv_pos_of_nonneg_value hf h0 hd hx.1 hx.2 (not_lt.mp hc)) (not_lt.mpr ha)

/-- **Exactly one zero when the slope at the origin is positive**, with the signs on both sides. -/
theorem zero_of_deriv_pos (hb : 0 < b) (hf : StrictConcaveOn ℝ (Icc 0 b) f) (hc : ContinuousOn f (Icc 0 b))
    (h0 : f 0 = 0) (hend : f b < 0) (hd : HasDerivWithinAt f a (Ioi 0) 0) (ha : 0 < a) :
    ∃ z ∈ Ioo 0 b, f z = 0 ∧ (∀ x ∈ Ioo 0 z, 0 < f x) ∧ (∀ x ∈ Ioc z b, f x < 0) := by
  obtain ⟨x1, hx1, hpos⟩ := exists_pos_of_deriv_pos hb h0 hd ha
  have hsub : Icc x1 b ⊆ Icc 0 b := Icc_subset_Icc_left hx1.1.le
  obtain ⟨z, hz, hfz⟩ := intermediate_value_Icc' hx1.2.le (hc.mono hsub) ⟨hend.le, hpos.le⟩
  have hz0 : 0 < z := lt_of_lt_of_le hx1.1 hz.1
  have hzb : z < b := by
    rcases lt_or_eq_of_le hz.2 with h | h
    · exact h
    · rw [h] at hfz; exact absurd hfz hend.ne
  refine ⟨z, ⟨hz0, hzb⟩, hfz, fun x hx => ?_, fun x hx => ?_⟩
  · exact pos_before hf h0 hx.1 hx.2 hzb.le hfz.ge
  · exact neg_after hf h0 hz0 hx.1 hx.2 hfz.le

/-- the zero is unique -/
theorem zero_unique (hf : StrictConcaveOn ℝ (Icc 0 b) f) (h0 : f 0 = 0) {z w : ℝ} (hz : z ∈ Ioc 0 b)
    (hw : w ∈ Ioc 0 b) (hfz : f z = 0) (hfw : f w = 0) : z = w := by
  rcases lt_trichotomy z w with h | h | h
  · exact absurd hfw (neg_after hf h0 hz.1 h hw.2 hfz.le).ne
  · exact h
  · exact absurd hfz (neg_after hf h0 hw.1 h hz.2 hfw.le).ne

/-- at the zero the derivative is negative -/
theorem deriv_neg_at_zero (hf : StrictConcaveOn ℝ (Icc 0 b) f) (h0 : f 0 = 0) {z d : ℝ} (hz : z ∈ Ioo 0 b)
    (hfz : f z = 0) (hdz : HasDerivAt f d z) : d < 0 := by
  have hx0 : 0 < z / 2 := by linarith [hz.1]
  have hx0z : z / 2 < z := by linarith [hz.1]
  have hp : 0 < f (z / 2) := pos_before hf h0 hx0 hx0z hz.2.le hfz.ge
  have ht : Tendsto (slope f z) (𝓝[>] z) (𝓝 d) :=
    (hasDerivAt_iff_tendsto_slope.mp hdz).mono_left (nhdsGT_le_nhdsNE z)
  have hev : ∀ᶠ x in 𝓝[>] z, slope f z x ≤ (f z - f (z / 2)) / (z - z / 2) := by
    filter_upwards [Ioo_mem_nhdsGT hz.2] with x hxm
    rw [slope_def_field]
    exact hf.concaveOn.slope_anti_adjacent ⟨hx0.le, by linarith [hz.2]⟩ ⟨by linarith [hz.1, hxm.1], hxm.2.le⟩ hx0z
      hxm.1
  have hle : d ≤ (f z - f (z / 2)) / (z - z / 2) := le_of_tendsto ht hev
  have hneg : (f z - f (z / 2)) / (z - z / 2) < 0 := by
    rw [hfz, zero_sub]
    exact div_neg_of_neg_of_pos (neg_neg_of_pos hp) (by linarith)
  exact lt_of_le_of_lt hle hneg

/-- **The count**, from a negative second derivative: `deriv^[2] f < 0` on `(0, b)` gives strict concavity. -/
theorem concave_count (hb : 0 < b) (hc : ContinuousOn f (Icc 0 b)) (h2 : ∀ x ∈ Ioo 0 b, deriv^[2] f x < 0)
    (h0 : f 0 = 0) (hend : f b < 0) (hd : HasDerivWithinAt f a (Ioi 0) 0) :
    (a ≤ 0 → ∀ x ∈ Ioc 0 b, f x < 0) ∧
    (0 < a → ∃! z, z ∈ Ioo 0 b ∧ f z = 0) ∧
    (∀ z ∈ Ioo 0 b, f z = 0 → ∀ d, HasDerivAt f d z → d < 0) := by
  have hf : StrictConcaveOn ℝ (Icc 0 b) f :=
    strictConcaveOn_of_deriv2_neg (convex_Icc 0 b) hc (by rwa [interior_Icc])
  refine ⟨neg_of_deriv_nonpos hf h0 hd, fun ha => ?_, fun z hz hfz d hdz => deriv_neg_at_zero hf h0 hz hfz hdz⟩
  obtain ⟨z, hz, hfz, _, _⟩ := zero_of_deriv_pos hb hf hc h0 hend hd ha
  refine ⟨z, ⟨hz, hfz⟩, fun w hw => ?_⟩
  exact zero_unique hf h0 ⟨hw.1.1, hw.1.2.le⟩ ⟨hz.1, hz.2.le⟩ hw.2 hfz

#print axioms neg_of_deriv_nonpos
#print axioms zero_of_deriv_pos
#print axioms zero_unique
#print axioms deriv_neg_at_zero
#print axioms concave_count
