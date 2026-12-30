/-
kernel-diagonal.md §7 for the real functions: the premises of the polynomial statements hold for
`ξ = sin ω`, `ζ = cos ω`, `m = 2ω/π`, `ϱ = 1/π` with `0 < ω < π/2`; the second derivative of the slope in the phase
is negative; and the count of the stationary points follows for every function with that second derivative.

Not in this file: the closed form of `S_s`, that `slopeSecond` is its second derivative, the value
`S_s(π/2) < 0` and the derivative `S_s'(0) = s κ(ι)/4`.  They are the hypotheses of `diagonal_count`.
-/
import DiagonalPolynomial
import ConcaveCount
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Convex.SpecificFunctions.Deriv

open Real Set

/-- `√2` between `4/3` and `3/2`, in the form used below -/
theorem sqrt_two_bounds : (4:ℝ)/3 < √2 ∧ √2 * √2 = 2 := by
  have h2 : √2 * √2 = 2 := Real.mul_self_sqrt (by norm_num)
  refine ⟨?_, h2⟩
  by_contra hc
  have hc' : √2 ≤ 4/3 := not_lt.mp hc
  have := mul_self_le_mul_self (Real.sqrt_nonneg 2) hc'
  rw [h2] at this
  norm_num at this

/-- concavity of the sine between `0` and `y`: `sin (t y) ≥ t sin y` for `0 ≤ t ≤ 1`, `0 ≤ y ≤ π` -/
theorem sin_chord {t y : ℝ} (ht0 : 0 ≤ t) (ht1 : t ≤ 1) (hy0 : 0 ≤ y) (hy : y ≤ π) : t * sin y ≤ sin (t * y) := by
  have h := strictConcaveOn_sin_Icc.concaveOn.2 (show (0:ℝ) ∈ Icc 0 π from ⟨le_rfl, pi_pos.le⟩)
    (show y ∈ Icc 0 π from ⟨hy0, hy⟩) (sub_nonneg.mpr ht1) ht0 (show 1 - t + t = 1 by ring)
  simpa using h

/-- **The premises of `smt/b0.smt2` … `b4.smt2` for the trigonometric quantities.** -/
theorem phasePremises_real {ω : ℝ} (h0 : 0 < ω) (h1 : ω < π / 2) :
    PhasePremises (sin ω) (cos ω) (2 * ω / π) (1 / π) := by
  have hpi := pi_pos
  have hu0 : 0 < sin ω := sin_pos_of_pos_of_lt_pi h0 (by linarith)
  have hv0 : 0 < cos ω := cos_pos_of_mem_Ioo ⟨by linarith, h1⟩
  have huv : sin ω * sin ω + cos ω * cos ω = 1 := by
    have := sin_sq_add_cos_sq ω
    nlinarith
  have hu1 : sin ω < 1 := by nlinarith
  have hv1 : cos ω < 1 := by nlinarith
  have hr1 : (7:ℝ)/22 < 1 / π := by
    rw [lt_div_iff₀ hpi]
    have := pi_lt_d4
    norm_num at this ⊢
    linarith
  have hr2 : 1 / π < (1:ℝ)/3 := by
    rw [div_lt_div_iff₀ hpi (by norm_num)]
    have := pi_gt_three
    linarith
  have hm1 : 2 * (1 / π) * sin ω ≤ 2 * ω / π := by
    have hs : sin ω ≤ ω := sin_le h0.le
    have e : 2 * (1 / π) * sin ω = 2 * sin ω / π := by ring
    rw [e]
    exact div_le_div_of_nonneg_right (by linarith) hpi.le
  have hm2 : 2 * ω / π ≤ sin ω := by
    have := mul_le_sin h0.le h1.le
    have e : 2 / π * ω = 2 * ω / π := by ring
    rwa [e] at this
  obtain ⟨hs43, hs2⟩ := sqrt_two_bounds
  have hsq0 : (0:ℝ) < √2 := by linarith
  refine ⟨hu0, hv0, hu1, hv1, huv, hr1, hr2, hm1, hm2, ?_⟩
  rcases le_total ω (π / 4) with hlow | hhigh
  · left
    -- sin ω ≤ √2/2
    have hsin : sin ω ≤ √2 / 2 := by
      rw [← sin_pi_div_four]
      exact sin_le_sin_of_le_of_le_pi_div_two (by linarith) (by linarith) hlow
    have c1 : 2 * sin ω * sin ω ≤ 1 := by
      have := mul_self_le_mul_self hu0.le hsin
      nlinarith
    -- sin ω ≥ (4ω/π) sin(π/4) = √2 · (2ω/π)
    have ht0 : 0 ≤ 4 * ω / π := by positivity
    have ht1 : 4 * ω / π ≤ 1 := by
      rw [div_le_one hpi]; linarith
    have hch := sin_chord ht0 ht1 (by positivity : (0:ℝ) ≤ π / 4) (by linarith)
    have e : 4 * ω / π * (π / 4) = ω := by field_simp
    rw [e, sin_pi_div_four] at hch
    have hm0 : 0 ≤ 2 * ω / π := by positivity
    have c2 : 4 * (2 * ω / π) ≤ 3 * sin ω := by
      have e2 : 4 * ω / π * (√2 / 2) = √2 * (2 * ω / π) := by ring
      rw [e2] at hch
      nlinarith
    exact ⟨c1, c2⟩
  · right
    have hsin : √2 / 2 ≤ sin ω := by
      rw [← sin_pi_div_four]
      exact sin_le_sin_of_le_of_le_pi_div_two (by linarith) h1.le hhigh
    have hcos : cos ω ≤ √2 / 2 := by
      rw [← cos_pi_div_four]
      exact cos_le_cos_of_nonneg_of_le_pi (by positivity) (by linarith) hhigh
    have c1 : 1 ≤ 2 * sin ω * sin ω := by
      have := mul_self_le_mul_self (by positivity : (0:ℝ) ≤ √2 / 2) hsin
      nlinarith
    have c2 : 1 ≤ 2 * (2 * ω / π) := by
      rw [show 2 * (2 * ω / π) = 4 * ω / π by ring, le_div_iff₀ hpi]
      linarith
    have c3 : 1 - cos ω ≤ 2 * ω / π := by
      have := one_sub_mul_le_cos h0.le h1.le
      have e : 2 / π * ω = 2 * ω / π := by ring
      rw [e] at this
      linarith
    -- sin(π/4) ≥ (π/(4ω)) sin ω
    have ht0 : 0 ≤ π / (4 * ω) := by positivity
    have ht1 : π / (4 * ω) ≤ 1 := by
      rw [div_le_one (by linarith)]; linarith
    have hch := sin_chord ht0 ht1 h0.le (by linarith)
    have e : π / (4 * ω) * ω = π / 4 := by field_simp
    rw [e, sin_pi_div_four] at hch
    -- sin ω ≤ √2 · (2ω/π)
    have hle : sin ω ≤ √2 * (2 * ω / π) := by
      have h4 : 0 < 4 * ω / π := by positivity
      have := mul_le_mul_of_nonneg_left hch h4.le
      have e1 : 4 * ω / π * (π / (4 * ω) * sin ω) = sin ω := by field_simp
      have e2 : 4 * ω / π * (√2 / 2) = √2 * (2 * ω / π) := by ring
      rw [e1, e2] at this
      exact this
    have hm0 : 0 ≤ 2 * ω / π := by positivity
    have c4 : sin ω * sin ω ≤ 2 * (2 * ω / π) * (2 * ω / π) := by
      have := mul_self_le_mul_self hu0.le hle
      nlinarith
    have c5 : 2 * cos ω * cos ω ≤ 1 := by
      have := mul_self_le_mul_self hv0.le hcos
      nlinarith
    exact ⟨c1, c2, c3, c4, c5⟩

/-- the second derivative in the phase of the slope `S_s` of kernel-diagonal.md §7, with `y = s sin ω`,
`p_< = 1/2 + ω/π`, `p_> = 1/2 - ω/π` -/
noncomputable def slopeSecond (s ω : ℝ) : ℝ :=
  -(4 / π) * tan ω
  + s * cos ω / π * ((1 + 3 * (1/2 - ω / π)) / (1 - s * sin ω) - (1 + 3 * (1/2 + ω / π)) / (1 + s * sin ω))
  + (1/2 + ω / π)^2 * (s * sin ω + s^2) / (1 + s * sin ω)^2
  + (1/2 - ω / π)^2 * (s * sin ω - s^2) / (1 - s * sin ω)^2

/-- `ζ (1 - s² ξ²)² S_s''` is the polynomial `slopeNumerator` -/
theorem slopeSecond_eq {s ω : ℝ} (hs0 : 0 < s) (hs1 : s ≤ 1) (h0 : 0 < ω) (h1 : ω < π / 2) :
    cos ω * (1 - (s * sin ω)^2)^2 * slopeSecond s ω = slopeNumerator s (sin ω) (cos ω) (2 * ω / π) (1 / π) := by
  obtain ⟨hu0, hv0, hu1, _, _, _, _, _, _, _⟩ := phasePremises_real h0 h1
  have hy1 : s * sin ω < 1 := by nlinarith
  have hy0 : 0 < s * sin ω := mul_pos hs0 hu0
  have d1 : 1 - s * sin ω ≠ 0 := by linarith
  have d2 : 1 + s * sin ω ≠ 0 := by linarith
  have d3 : cos ω ≠ 0 := hv0.ne'
  have d4 : π ≠ 0 := pi_pos.ne'
  unfold slopeSecond slopeNumerator
  rw [tan_eq_sin_div_cos]
  field_simp
  ring

/-- **kernel-diagonal.md §7, concavity.**  `S_s''(ω) < 0` for `0 < s < 1` and `0 < ω < π/2`. -/
theorem slopeSecond_neg {s ω : ℝ} (hs0 : 0 < s) (hs1 : s < 1) (h0 : 0 < ω) (h1 : ω < π / 2) :
    slopeSecond s ω < 0 := by
  have hp := phasePremises_real h0 h1
  have hn := slopeNumerator_neg s (sin ω) (cos ω) (2 * ω / π) (1 / π) hs0 hs1 hp
  rw [← slopeSecond_eq hs0 hs1.le h0 h1] at hn
  obtain ⟨hu0, hv0, hu1, _, _, _, _, _, _, _⟩ := hp
  have hy0 : 0 < s * sin ω := mul_pos hs0 hu0
  have hy1 : s * sin ω < 1 := by nlinarith
  have hy : (s * sin ω)^2 < 1 := by nlinarith [mul_pos (sub_pos.mpr hy1) hy0]
  have hpos : 0 < cos ω * (1 - (s * sin ω)^2)^2 := mul_pos hv0 (pow_pos (sub_pos.mpr hy) 2)
  by_contra hc
  exact absurd hn (not_lt.mpr (mul_nonneg hpos.le (not_lt.mp hc)))

/-- **kernel-diagonal.md §7, the count.**  Let `S` be continuous on `[0, π/2]` with second derivative
`slopeSecond s` on the open interval, `S 0 = 0`, `S (π/2) < 0` and right derivative `a` at `0`.  If `a ≤ 0`, `S` is
negative on `(0, π/2]`; if `a > 0`, `S` has exactly one zero in `(0, π/2)`; and at a zero its derivative is
negative. -/
theorem diagonal_count {S : ℝ → ℝ} {s a : ℝ} (hs0 : 0 < s) (hs1 : s < 1)
    (hc : ContinuousOn S (Icc 0 (π / 2))) (h2 : ∀ ω ∈ Ioo 0 (π / 2), deriv^[2] S ω = slopeSecond s ω)
    (hS0 : S 0 = 0) (hend : S (π / 2) < 0) (hd : HasDerivWithinAt S a (Ioi 0) 0) :
    (a ≤ 0 → ∀ ω ∈ Ioc 0 (π / 2), S ω < 0) ∧
    (0 < a → ∃! ω, ω ∈ Ioo 0 (π / 2) ∧ S ω = 0) ∧
    (∀ ω ∈ Ioo 0 (π / 2), S ω = 0 → ∀ d, HasDerivAt S d ω → d < 0) :=
  concave_count (by positivity) hc (fun ω hω => by rw [h2 ω hω]; exact slopeSecond_neg hs0 hs1 hω.1 hω.2) hS0
    hend hd

#print axioms phasePremises_real
#print axioms slopeSecond_eq
#print axioms slopeSecond_neg
#print axioms diagonal_count
