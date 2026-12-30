/-
kernel-diagonal.md §7, the concavity of the slope in the phase, in polynomial form over an arbitrary linearly
ordered field: the Bernstein expansion of `ζ (1 - s² ξ²)² S_s''(ω)` and its sign.

`u`, `v`, `m`, `r` stand for `ξ = sin ω`, `ζ = cos ω`, `m = 2ω/π`, `ϱ = 1/π`.  `Diagonal.lean` supplies the premises
for the real functions.
-/
import PolynomialInequalities

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- `ζ (1 - y²)² S_s''` with `y = s ξ`, `p = (1 + m)/2`, `q = (1 - m)/2`, the denominators of `S_s''` cleared -/
def slopeNumerator (s u v m r : K) : K :=
  -(4*r*u*(1 - (s*u)^2)^2)
  + s*v^2*r*((1 + 3*((1 - m)/2))*(1 - s*u)*(1 + s*u)^2 - (1 + 3*((1 + m)/2))*(1 + s*u)*(1 - s*u)^2)
  + v*((1 + m)/2)^2*(s*u + s^2)*(1 - s*u)^2
  + v*((1 - m)/2)^2*(s*u - s^2)*(1 + s*u)^2

/-- the Bernstein coefficients `B_0, …, B_4` of kernel-diagonal.md §7 -/
def bern0 (u r : K) : K := -(4*r*u)
def bern1 (u v m r : K) : K := -(4*r*u) - 3/4*r*m*v*v + 1/8*(1 + m*m)*u*v
def bern2 (u v m r : K) : K := -(r*u*(19/6 - u*u/2)) - 3/2*r*m*v*v + 1/4*(1 + m*m)*u*v + m*v*(1/6 - u*u/3)
def bern3 (u v m r : K) : K :=
  v*(1/8*(1 + m*m)*u*(1 + u*u) + m*(1/2 - u*u) - r*v*(3/2*u + 3/4*m*(3 - u*u)))
def bern4 (u v m r : K) : K := v*v*v/2*(2*m - (1 + m*m)*u - 2*r*v*(3*m - u))

/-- **The Bernstein expansion**, an identity modulo `u² + v² = 1`; `expansion.py` checks the same with sympy -/
theorem bernstein_expansion (s u v m r : K) (huv : u*u + v*v = 1) :
    slopeNumerator s u v m r
      = bern0 u r*(1 - s)^4 + 4*bern1 u v m r*s*(1 - s)^3 + 6*bern2 u v m r*s^2*(1 - s)^2
        + 4*bern3 u v m r*s^3*(1 - s) + bern4 u v m r*s^4 := by
  have key : slopeNumerator s u v m r
      - (bern0 u r*(1 - s)^4 + 4*bern1 u v m r*s*(1 - s)^3 + 6*bern2 u v m r*s^2*(1 - s)^2
        + 4*bern3 u v m r*s^3*(1 - s) + bern4 u v m r*s^4)
      = ((1/2)*s^4*u*v + (-1)*m*s^4*v + (-7)*r*s^4*u + (-4)*r*s^4*u^3 + (5)*r*s^2*u + (6)*r*s^3*u
        + (1/2)*m^2*s^4*u*v + (-1)*r*s^4*u*v^2 + (3)*m*r*s^4*v^2) * (u*u + v*v - 1) := by
    unfold slopeNumerator bern0 bern1 bern2 bern3 bern4
    ring
  have z : u*u + v*v - 1 = 0 := by linarith
  rw [z, mul_zero] at key
  linarith

/-- the premises on the trigonometric quantities for a phase `ω ≤ π/4` (first cases of `smt/b3.smt2`,
`smt/b4.smt2`) or `ω ≥ π/4` (second cases) -/
def PhasePremises (u v m r : K) : Prop :=
  0 < u ∧ 0 < v ∧ u < 1 ∧ v < 1 ∧ u*u + v*v = 1 ∧ 7/22 < r ∧ r < 1/3 ∧ 2*r*u ≤ m ∧ m ≤ u ∧
  ((2*u*u ≤ 1 ∧ 4*m ≤ 3*u) ∨ (1 ≤ 2*u*u ∧ 1 ≤ 2*m ∧ 1 - v ≤ m ∧ u*u ≤ 2*m*m ∧ 2*v*v ≤ 1))

/-- every Bernstein coefficient is negative -/
theorem bern_neg (u v m r : K) (h : PhasePremises u v m r) :
    bern0 u r < 0 ∧ bern1 u v m r < 0 ∧ bern2 u v m r < 0 ∧ bern3 u v m r < 0 ∧ bern4 u v m r < 0 := by
  obtain ⟨hu0, hv0, hu1, hv1, huv, hr1, hr2, hm1, hm2, hcase⟩ := h
  have n0 : bern0 u r < 0 := b0 u r hu0 hr1
  have n1 : bern1 u v m r < 0 := b1 u v m r hu0 hv0 hu1 hv1 hr1 hr2 hm1 hm2
  have n2 : bern2 u v m r < 0 := b2 u v m r hu0 hv0 hu1 hv1 huv hr1 hr2 hm1 hm2
  have v3 : 0 < v*v*v/2 := by
    have := mul_pos (mul_pos hv0 hv0) hv0
    linarith
  rcases hcase with ⟨hl3, hl4⟩ | ⟨hh, hmh, hmv, hmu, hvv⟩
  · have k3 := b3_low u v m r hu0 hv0 huv hr1 hr2 hm1 hm2 hl3
    have k4 := b4_low u v m r hu0 hv0 hv1 huv hr1 hr2 hm1 hl4
    exact ⟨n0, n1, n2, mul_neg_of_pos_of_neg hv0 k3, mul_neg_of_pos_of_neg v3 k4⟩
  · have k3 := b3_high u v m r hu0 hv0 hu1 hv1 huv hr1 hr2 hm2 hh hmh hmv
    have k4 := b4_high u v m r hu0 hv0 huv hr1 hr2 hm1 hm2 hmu hvv
    exact ⟨n0, n1, n2, mul_neg_of_pos_of_neg hv0 k3, mul_neg_of_pos_of_neg v3 k4⟩

/-- **kernel-diagonal.md §7, concavity, polynomial form.**  For `0 < s < 1` and the premises on the phase,
`ζ (1 - s² ξ²)² S_s'' < 0`. -/
theorem slopeNumerator_neg (s u v m r : K) (hs0 : 0 < s) (hs1 : s < 1) (h : PhasePremises u v m r) :
    slopeNumerator s u v m r < 0 := by
  obtain ⟨n0, n1, n2, n3, n4⟩ := bern_neg u v m r h
  rw [bernstein_expansion s u v m r h.2.2.2.2.1]
  have t : 0 < 1 - s := sub_pos.mpr hs1
  have e0 : bern0 u r*(1 - s)^4 < 0 := mul_neg_of_neg_of_pos n0 (pow_pos t 4)
  have e1 : 4*bern1 u v m r*s*(1 - s)^3 < 0 := by
    have : 0 < s*(1 - s)^3 := mul_pos hs0 (pow_pos t 3)
    nlinarith [mul_neg_of_neg_of_pos n1 this]
  have e2 : 6*bern2 u v m r*s^2*(1 - s)^2 < 0 := by
    have : 0 < s^2*(1 - s)^2 := mul_pos (pow_pos hs0 2) (pow_pos t 2)
    nlinarith [mul_neg_of_neg_of_pos n2 this]
  have e3 : 4*bern3 u v m r*s^3*(1 - s) < 0 := by
    have : 0 < s^3*(1 - s) := mul_pos (pow_pos hs0 3) t
    nlinarith [mul_neg_of_neg_of_pos n3 this]
  have e4 : bern4 u v m r*s^4 < 0 := mul_neg_of_neg_of_pos n4 (pow_pos hs0 4)
  linarith

/-- the same at `s = 1`, where the expansion reduces to `B_4` -/
theorem slopeNumerator_neg_one (u v m r : K) (h : PhasePremises u v m r) : slopeNumerator 1 u v m r < 0 := by
  obtain ⟨_, _, _, _, n4⟩ := bern_neg u v m r h
  rw [bernstein_expansion 1 u v m r h.2.2.2.2.1]
  norm_num
  exact n4

#print axioms bernstein_expansion
#print axioms bern_neg
#print axioms slopeNumerator_neg
#print axioms slopeNumerator_neg_one
