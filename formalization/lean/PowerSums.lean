/-
The lemma on power sums of classification.md §2, in algebraic form: four elements of a commutative ring
with an absolute value that takes the values 2 and 3 at 2 and 3, 69/100 in the place of ln 2, and the first four power sums.
Checked with Lean 4.37.0-rc2 and Mathlib; see ../README.md.
-/
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity.Basic
import Mathlib.Algebra.Order.AbsoluteValue.Basic

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- The truncated exponential series dominates the sum of the first four coefficients of
exp(b1 z + b2 z^2/2 + b3 z^3/3 + b4 z^4/4). -/
theorem exp_coefficients (b1 b2 b3 b4 : K) (h1 : 0 ≤ b1) (h2 : 0 ≤ b2) (h3 : 0 ≤ b3) (h4 : 0 ≤ b4) :
    b1 + (b1*b1 + b2)/2 + ((b1*b1 + b2)/2*b1 + b1*b2 + b3)/3
      + (((b1*b1 + b2)/2*b1 + b1*b2 + b3)/3*b1 + (b1*b1 + b2)/2*b2 + b1*b3 + b4)/4
    ≤ (b1 + b2/2 + b3/3 + b4/4) + (b1 + b2/2 + b3/3 + b4/4)^2/2
      + (b1 + b2/2 + b3/3 + b4/4)^3/6 + (b1 + b2/2 + b3/3 + b4/4)^4/24 := by
  have e : (b1 + b2/2 + b3/3 + b4/4) + (b1 + b2/2 + b3/3 + b4/4)^2/2
      + (b1 + b2/2 + b3/3 + b4/4)^3/6 + (b1 + b2/2 + b3/3 + b4/4)^4/24
      - (b1 + (b1*b1 + b2)/2 + ((b1*b1 + b2)/2*b1 + b1*b2 + b3)/3
      + (((b1*b1 + b2)/2*b1 + b1*b2 + b3)/3*b1 + (b1*b1 + b2)/2*b2 + b1*b3 + b4)/4)
      = 1/12*(b1^3*b2) + 1/18*(b1^3*b3) + 1/24*(b1^3*b4) + 1/16*(b1^2*b2^2) + 1/12*(b1^2*b2*b3) + 1/16*(b1^2*b2*b4) + 1/36*(b1^2*b3^2) + 1/24*(b1^2*b3*b4) + 1/6*(b1^2*b3) + 1/64*(b1^2*b4^2) + 1/8*(b1^2*b4) + 1/48*(b1*b2^3) + 1/24*(b1*b2^2*b3) + 1/32*(b1*b2^2*b4) + 1/8*(b1*b2^2) + 1/36*(b1*b2*b3^2) + 1/24*(b1*b2*b3*b4) + 1/6*(b1*b2*b3) + 1/64*(b1*b2*b4^2) + 1/8*(b1*b2*b4) + 1/162*(b1*b3^3) + 1/72*(b1*b3^2*b4) + 1/18*(b1*b3^2) + 1/96*(b1*b3*b4^2) + 1/12*(b1*b3*b4) + 1/384*(b1*b4^3) + 1/32*(b1*b4^2) + 1/4*(b1*b4) + 1/384*(b2^4) + 1/144*(b2^3*b3) + 1/192*(b2^3*b4) + 1/48*(b2^3) + 1/144*(b2^2*b3^2) + 1/96*(b2^2*b3*b4) + 1/24*(b2^2*b3) + 1/256*(b2^2*b4^2) + 1/32*(b2^2*b4) + 1/324*(b2*b3^3) + 1/144*(b2*b3^2*b4) + 1/36*(b2*b3^2) + 1/192*(b2*b3*b4^2) + 1/24*(b2*b3*b4) + 1/6*(b2*b3) + 1/768*(b2*b4^3) + 1/64*(b2*b4^2) + 1/8*(b2*b4) + 1/1944*(b3^4) + 1/648*(b3^3*b4) + 1/162*(b3^3) + 1/576*(b3^2*b4^2) + 1/72*(b3^2*b4) + 1/18*(b3^2) + 1/1152*(b3*b4^3) + 1/96*(b3*b4^2) + 1/12*(b3*b4) + 1/6144*(b4^4) + 1/384*(b4^3) + 1/32*(b4^2) := by ring
  have p : 0 ≤ 1/12*(b1^3*b2) + 1/18*(b1^3*b3) + 1/24*(b1^3*b4) + 1/16*(b1^2*b2^2) + 1/12*(b1^2*b2*b3) + 1/16*(b1^2*b2*b4) + 1/36*(b1^2*b3^2) + 1/24*(b1^2*b3*b4) + 1/6*(b1^2*b3) + 1/64*(b1^2*b4^2) + 1/8*(b1^2*b4) + 1/48*(b1*b2^3) + 1/24*(b1*b2^2*b3) + 1/32*(b1*b2^2*b4) + 1/8*(b1*b2^2) + 1/36*(b1*b2*b3^2) + 1/24*(b1*b2*b3*b4) + 1/6*(b1*b2*b3) + 1/64*(b1*b2*b4^2) + 1/8*(b1*b2*b4) + 1/162*(b1*b3^3) + 1/72*(b1*b3^2*b4) + 1/18*(b1*b3^2) + 1/96*(b1*b3*b4^2) + 1/12*(b1*b3*b4) + 1/384*(b1*b4^3) + 1/32*(b1*b4^2) + 1/4*(b1*b4) + 1/384*(b2^4) + 1/144*(b2^3*b3) + 1/192*(b2^3*b4) + 1/48*(b2^3) + 1/144*(b2^2*b3^2) + 1/96*(b2^2*b3*b4) + 1/24*(b2^2*b3) + 1/256*(b2^2*b4^2) + 1/32*(b2^2*b4) + 1/324*(b2*b3^3) + 1/144*(b2*b3^2*b4) + 1/36*(b2*b3^2) + 1/192*(b2*b3*b4^2) + 1/24*(b2*b3*b4) + 1/6*(b2*b3) + 1/768*(b2*b4^3) + 1/64*(b2*b4^2) + 1/8*(b2*b4) + 1/1944*(b3^4) + 1/648*(b3^3*b4) + 1/162*(b3^3) + 1/576*(b3^2*b4^2) + 1/72*(b3^2*b4) + 1/18*(b3^2) + 1/1152*(b3*b4^3) + 1/96*(b3*b4^2) + 1/12*(b3*b4) + 1/6144*(b4^4) + 1/384*(b4^3) + 1/32*(b4^2) := by positivity
  linarith

/-- y + y^2/2 + y^3/6 + y^4/24 ≥ 1 forces y ≥ 69/100 -/
theorem exp_truncated (y : K) (h0 : 0 ≤ y) (h : 1 ≤ y + y^2/2 + y^3/6 + y^4/24) : 69/100 ≤ y := by
  by_contra hc
  have hy : y < 69/100 := not_le.mp hc
  have y2 : y^2 ≤ (69/100)^2 := pow_le_pow_left₀ h0 hy.le 2
  have y3 : y^3 ≤ (69/100)^3 := pow_le_pow_left₀ h0 hy.le 3
  have y4 : y^4 ≤ (69/100)^4 := pow_le_pow_left₀ h0 hy.le 4
  norm_num at y2 y3 y4
  linarith

/-- The real-variable core of the lemma on power sums: from the recurrences of Newton for bounds q_k of the
elementary symmetric functions and 1 ≤ q1 + q2 + q3 + q4. -/
theorem power_sum_core (b1 b2 b3 b4 q1 q2 q3 q4 : K) (h1 : 0 ≤ b1) (h2 : 0 ≤ b2) (h3 : 0 ≤ b3) (h4 : 0 ≤ b4)
    (n1 : q1 ≤ b1) (n2 : 2*q2 ≤ q1*b1 + b2) (n3 : 3*q3 ≤ q2*b1 + q1*b2 + b3)
    (n4 : 4*q4 ≤ q3*b1 + q2*b2 + q1*b3 + b4) (hs : 1 ≤ q1 + q2 + q3 + q4) :
    69/100 ≤ b1 + b2/2 + b3/3 + b4/4 := by
  have m2 : q2 ≤ (b1*b1 + b2)/2 := by
    have := mul_le_mul_of_nonneg_right n1 h1
    linarith
  have m3 : q3 ≤ ((b1*b1 + b2)/2*b1 + b1*b2 + b3)/3 := by
    have a := mul_le_mul_of_nonneg_right m2 h1
    have b := mul_le_mul_of_nonneg_right n1 h2
    linarith
  have m4 : q4 ≤ (((b1*b1 + b2)/2*b1 + b1*b2 + b3)/3*b1 + (b1*b1 + b2)/2*b2 + b1*b3 + b4)/4 := by
    have a := mul_le_mul_of_nonneg_right m3 h1
    have b := mul_le_mul_of_nonneg_right m2 h2
    have c := mul_le_mul_of_nonneg_right n1 h3
    linarith
  have E := exp_coefficients b1 b2 b3 b4 h1 h2 h3 h4
  exact exp_truncated _ (by linarith) (by linarith)

section
variable {R : Type*} [CommRing R] (abv : AbsoluteValue R K)

/-- Lemma (power sums) of classification.md §2 in algebraic form, before the Cauchy–Schwarz step.
For u1 ≠ 0 among four elements, with A_n the power sums and x = 1 / |u1|:
|A_1| x + |A_2| x^2 / 2 + |A_3| x^3 / 3 + |A_4| x^4 / 4 ≥ 69/100, where 69/100 < ln 2 stands for ln 2. -/
theorem power_sum_linear (h2 : abv 2 = 2) (h3 : abv 3 = 3) (u1 u2 u3 u4 : R) (hu : 0 < abv u1) :
    69/100 ≤ abv (u1 + u2 + u3 + u4) * (abv u1)⁻¹ + abv (u1^2 + u2^2 + u3^2 + u4^2) * (abv u1)⁻¹^2 / 2
      + abv (u1^3 + u2^3 + u3^3 + u4^3) * (abv u1)⁻¹^3 / 3 + abv (u1^4 + u2^4 + u3^4 + u4^4) * (abv u1)⁻¹^4 / 4 := by
  set A1 := u1 + u2 + u3 + u4 with hA1
  set A2 := u1^2 + u2^2 + u3^2 + u4^2 with hA2
  set A3 := u1^3 + u2^3 + u3^3 + u4^3 with hA3
  set A4 := u1^4 + u2^4 + u3^4 + u4^4 with hA4
  set e2 := u1*u2 + u1*u3 + u1*u4 + u2*u3 + u2*u4 + u3*u4 with he2
  set e3 := u1*u2*u3 + u1*u2*u4 + u1*u3*u4 + u2*u3*u4 with he3
  set e4 := u1*u2*u3*u4 with he4
  set r := abv u1 with hr
  set x := r⁻¹ with hx
  have x0 : 0 ≤ x := inv_nonneg.mpr hu.le
  have hxr : x * r = 1 := inv_mul_cancel₀ (ne_of_gt hu)
  have h4 : abv 4 = 4 := by
    have : (4:R) = 2*2 := by norm_num
    rw [this, map_mul, h2]; norm_num
  -- Newton's identities
  have N2 : 2 * abv e2 ≤ abv A1 * abv A1 + abv A2 := by
    have id : 2*e2 = A1*A1 + -A2 := by rw [he2, hA1, hA2]; ring
    have := abv.add_le (A1*A1) (-A2)
    rw [← id, map_mul, map_mul, abv.map_neg, h2] at this
    exact this
  have N3 : 3 * abv e3 ≤ abv e2 * abv A1 + abv A1 * abv A2 + abv A3 := by
    have id : 3*e3 = e2*A1 + (-(A1*A2) + A3) := by rw [he2, he3, hA1, hA2, hA3]; ring
    have a := abv.add_le (e2*A1) (-(A1*A2) + A3)
    have b := abv.add_le (-(A1*A2)) A3
    rw [← id, map_mul, map_mul, h3] at a
    rw [abv.map_neg, map_mul] at b
    linarith
  have N4 : 4 * abv e4 ≤ abv e3 * abv A1 + abv e2 * abv A2 + abv A1 * abv A3 + abv A4 := by
    have id : 4*e4 = e3*A1 + (-(e2*A2) + (A1*A3 + -A4)) := by rw [he2, he3, he4, hA1, hA2, hA3, hA4]; ring
    have a := abv.add_le (e3*A1) (-(e2*A2) + (A1*A3 + -A4))
    have b := abv.add_le (-(e2*A2)) (A1*A3 + -A4)
    have c := abv.add_le (A1*A3) (-A4)
    rw [← id, abv.map_mul 4 e4, h4, abv.map_mul e3 A1] at a
    rw [abv.map_neg, abv.map_mul e2 A2] at b
    rw [abv.map_neg, abv.map_mul A1 A3] at c
    linarith
  -- u1 is a root of the polynomial with the elementary symmetric functions as coefficients
  have root : r^4 ≤ abv A1 * r^3 + abv e2 * r^2 + abv e3 * r + abv e4 := by
    have id : u1*u1*u1*u1 = A1*(u1*u1*u1) + (-(e2*(u1*u1)) + (e3*u1 + -e4)) := by rw [he2, he3, he4, hA1]; ring
    have a := abv.add_le (A1*(u1*u1*u1)) (-(e2*(u1*u1)) + (e3*u1 + -e4))
    have b := abv.add_le (-(e2*(u1*u1))) (e3*u1 + -e4)
    have c := abv.add_le (e3*u1) (-e4)
    rw [← id, abv.map_mul (u1*u1*u1) u1, abv.map_mul A1 (u1*u1*u1), abv.map_mul (u1*u1) u1, abv.map_mul u1 u1] at a
    rw [abv.map_neg, abv.map_mul e2 (u1*u1), abv.map_mul u1 u1] at b
    rw [abv.map_neg, abv.map_mul e3 u1] at c
    rw [← hr] at a b c
    linarith
  have hs : 1 ≤ abv A1 * x + abv e2 * x^2 + abv e3 * x^3 + abv e4 * x^4 := by
    have m := mul_le_mul_of_nonneg_left root (pow_nonneg x0 4)
    have l : x^4 * r^4 = 1 := by rw [← mul_pow, hxr, one_pow]
    have rr : x^4 * (abv A1 * r^3 + abv e2 * r^2 + abv e3 * r + abv e4)
        = abv A1 * (x*(x*r)^3) + abv e2 * (x^2*(x*r)^2) + abv e3 * (x^3*(x*r)) + abv e4 * x^4 := by ring
    rw [l, rr, hxr] at m
    simpa using m
  have n2 : 2 * (abv e2 * x^2) ≤ (abv A1 * x) * (abv A1 * x) + abv A2 * x^2 := by
    have := mul_le_mul_of_nonneg_right N2 (pow_nonneg x0 2)
    linarith
  have n3 : 3 * (abv e3 * x^3) ≤ (abv e2 * x^2) * (abv A1 * x) + (abv A1 * x) * (abv A2 * x^2) + abv A3 * x^3 := by
    have := mul_le_mul_of_nonneg_right N3 (pow_nonneg x0 3)
    linarith
  have n4 : 4 * (abv e4 * x^4) ≤ (abv e3 * x^3) * (abv A1 * x) + (abv e2 * x^2) * (abv A2 * x^2)
      + (abv A1 * x) * (abv A3 * x^3) + abv A4 * x^4 := by
    have := mul_le_mul_of_nonneg_right N4 (pow_nonneg x0 4)
    linarith
  have key := power_sum_core (abv A1 * x) (abv A2 * x^2) (abv A3 * x^3) (abv A4 * x^4)
    (abv A1 * x) (abv e2 * x^2) (abv e3 * x^3) (abv e4 * x^4)
    (mul_nonneg (abv.nonneg _) x0) (mul_nonneg (abv.nonneg _) (pow_nonneg x0 2))
    (mul_nonneg (abv.nonneg _) (pow_nonneg x0 3)) (mul_nonneg (abv.nonneg _) (pow_nonneg x0 4))
    le_rfl n2 n3 n4 hs
  exact key

/-- Lemma (power sums) of classification.md §2 for the first four power sums, with 69/100 for ln 2:
if 0 < ρ ≤ |u1| then  sum_{n ≤ 4} |A_n|^2 / n^2 ≥ (69/100)^2 / (ρ^-2 + ρ^-4 + ρ^-6 + ρ^-8). -/
theorem power_sum (h2 : abv 2 = 2) (h3 : abv 3 = 3) (u1 u2 u3 u4 : R) (ρ : K) (hρ : 0 < ρ) (hu : ρ ≤ abv u1) :
    (69/100)^2 ≤ ((abv (u1 + u2 + u3 + u4))^2 + (abv (u1^2 + u2^2 + u3^2 + u4^2))^2/4
      + (abv (u1^3 + u2^3 + u3^3 + u4^3))^2/9 + (abv (u1^4 + u2^4 + u3^4 + u4^4))^2/16)
      * (ρ⁻¹^2 + ρ⁻¹^4 + ρ⁻¹^6 + ρ⁻¹^8) := by
  have hr : 0 < abv u1 := lt_of_lt_of_le hρ hu
  have lin := power_sum_linear abv h2 h3 u1 u2 u3 u4 hr
  set a1 := abv (u1 + u2 + u3 + u4)
  set a2 := abv (u1^2 + u2^2 + u3^2 + u4^2)
  set a3 := abv (u1^3 + u2^3 + u3^3 + u4^3)
  set a4 := abv (u1^4 + u2^4 + u3^4 + u4^4)
  set x := (abv u1)⁻¹
  set z := ρ⁻¹
  have x0 : 0 ≤ x := inv_nonneg.mpr hr.le
  have xz : x ≤ z := inv_anti₀ hρ hu
  have sq : (69/100:K)^2 ≤ (a1*x + a2*x^2/2 + a3*x^3/3 + a4*x^4/4)^2 := pow_le_pow_left₀ (by norm_num) lin 2
  have cs : (a1*x + a2*x^2/2 + a3*x^3/3 + a4*x^4/4)^2
      ≤ (a1^2 + a2^2/4 + a3^2/9 + a4^2/16) * (x^2 + x^4 + x^6 + x^8) := by
    linarith [sq_nonneg (a1*x^2 - a2/2*x), sq_nonneg (a1*x^3 - a3/3*x), sq_nonneg (a1*x^4 - a4/4*x),
      sq_nonneg (a2/2*x^3 - a3/3*x^2), sq_nonneg (a2/2*x^4 - a4/4*x^2), sq_nonneg (a3/3*x^4 - a4/4*x^3)]
  have mono : x^2 + x^4 + x^6 + x^8 ≤ z^2 + z^4 + z^6 + z^8 := by
    have p2 := pow_le_pow_left₀ x0 xz 2
    have p4 := pow_le_pow_left₀ x0 xz 4
    have p6 := pow_le_pow_left₀ x0 xz 6
    have p8 := pow_le_pow_left₀ x0 xz 8
    linarith
  have S0 : 0 ≤ a1^2 + a2^2/4 + a3^2/9 + a4^2/16 := by
    have := sq_nonneg a1; have := sq_nonneg a2; have := sq_nonneg a3; have := sq_nonneg a4
    linarith
  have := mul_le_mul_of_nonneg_left mono S0
  linarith
end

#print axioms exp_coefficients
#print axioms exp_truncated
#print axioms power_sum_core
#print axioms power_sum_linear
#print axioms power_sum
