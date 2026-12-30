/-
Sums over the pairs of unit vectors, over an arbitrary linearly ordered field.

configuration-theory.md §2 (longitudes on one parallel, unit vectors in the plane): the bounds `∑ c ≥ -3/2` for three
and `∑ c ≥ -2`, `∑ c² ≥ 2` for four unit vectors, each as one statement, and the two lower bounds of the theorem,
`3 F(-1/2)` and `4 F(0) + 2 F(-1)`, from the minorants of `F` used in its proof.

report.md §4 and area-covariance-kernel.md §9 (cone points on the sphere, unit vectors in space): the bound
`∑ α_j α_l A_j·A_l ≥ -Q/2`, the Jensen bound for equal weights from a supporting line, and the bound across
signatures.

The cases of equality are outside this file.
-/
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity.Basic

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-! ### Unit vectors in the plane -/

/-- the inner product of two unit vectors of the plane lies in `[-1, 1]` -/
theorem inner_bounds (x1 y1 x2 y2 : K) (h1 : x1*x1 + y1*y1 = 1) (h2 : x2*x2 + y2*y2 = 1) :
    -1 ≤ x1*x2 + y1*y2 ∧ x1*x2 + y1*y2 ≤ 1 := by
  constructor
  · nlinarith [mul_self_nonneg (x1 + x2), mul_self_nonneg (y1 + y2)]
  · nlinarith [mul_self_nonneg (x1 - x2), mul_self_nonneg (y1 - y2)]

/-- three unit vectors: `∑_{j<l} c_jl ≥ -3/2` -/
theorem triangle_sum (x1 y1 x2 y2 x3 y3 : K) (h1 : x1*x1 + y1*y1 = 1) (h2 : x2*x2 + y2*y2 = 1)
    (h3 : x3*x3 + y3*y3 = 1) :
    -(3/2) ≤ (x1*x2 + y1*y2) + (x1*x3 + y1*y3) + (x2*x3 + y2*y3) := by
  nlinarith [mul_self_nonneg (x1 + x2 + x3), mul_self_nonneg (y1 + y2 + y3)]

/-- four unit vectors: `∑_{j<l} c_jl ≥ -2` -/
theorem square_sum (x1 y1 x2 y2 x3 y3 x4 y4 : K) (h1 : x1*x1 + y1*y1 = 1) (h2 : x2*x2 + y2*y2 = 1)
    (h3 : x3*x3 + y3*y3 = 1) (h4 : x4*x4 + y4*y4 = 1) :
    -2 ≤ (x1*x2 + y1*y2) + (x1*x3 + y1*y3) + (x1*x4 + y1*y4) + (x2*x3 + y2*y3) + (x2*x4 + y2*y4)
      + (x3*x4 + y3*y4) := by
  nlinarith [mul_self_nonneg (x1 + x2 + x3 + x4), mul_self_nonneg (y1 + y2 + y3 + y4)]

/-- four unit vectors of the plane: `∑_{j<l} c_jl² ≥ 2`.  With `M = ∑ u_j u_jᵀ = [[a, b], [b, d]]`:
`tr M = 4`, `tr M² = 4 + 2 ∑ c²` and `tr M² - (tr M)²/2 = (a - d)²/2 + 2 b²`. -/
theorem square_sum_sq (x1 y1 x2 y2 x3 y3 x4 y4 : K) (h1 : x1*x1 + y1*y1 = 1) (h2 : x2*x2 + y2*y2 = 1)
    (h3 : x3*x3 + y3*y3 = 1) (h4 : x4*x4 + y4*y4 = 1) :
    2 ≤ (x1*x2 + y1*y2)^2 + (x1*x3 + y1*y3)^2 + (x1*x4 + y1*y4)^2 + (x2*x3 + y2*y3)^2 + (x2*x4 + y2*y4)^2
      + (x3*x4 + y3*y4)^2 := by
  have tr : (x1*x1 + x2*x2 + x3*x3 + x4*x4) + (y1*y1 + y2*y2 + y3*y3 + y4*y4) = 4 := by linarith
  -- tr M² = a² + 2 b² + d² = ∑_{j,l} c_jl² = ∑_j |u_j|⁴ + 2 ∑_{j<l} c_jl²
  have trsq : (x1*x1 + x2*x2 + x3*x3 + x4*x4)^2 + 2*(x1*y1 + x2*y2 + x3*y3 + x4*y4)^2
      + (y1*y1 + y2*y2 + y3*y3 + y4*y4)^2
      = (x1*x1 + y1*y1)^2 + (x2*x2 + y2*y2)^2 + (x3*x3 + y3*y3)^2 + (x4*x4 + y4*y4)^2
        + 2*((x1*x2 + y1*y2)^2 + (x1*x3 + y1*y3)^2 + (x1*x4 + y1*y4)^2 + (x2*x3 + y2*y3)^2 + (x2*x4 + y2*y4)^2
          + (x3*x4 + y3*y4)^2) := by ring
  rw [h1, h2, h3, h4] at trsq
  have key : 8 ≤ (x1*x1 + x2*x2 + x3*x3 + x4*x4)^2 + 2*(x1*y1 + x2*y2 + x3*y3 + x4*y4)^2
      + (y1*y1 + y2*y2 + y3*y3 + y4*y4)^2 := by
    have e : y1*y1 + y2*y2 + y3*y3 + y4*y4 = 4 - (x1*x1 + x2*x2 + x3*x3 + x4*x4) := by linarith
    rw [e]
    nlinarith [sq_nonneg (x1*x1 + x2*x2 + x3*x3 + x4*x4 - 2), sq_nonneg (x1*y1 + x2*y2 + x3*y3 + x4*y4)]
  linarith

/-- **configuration-theory.md §2, `n = 3`.**  If `F` lies above a line of slope `m ≥ 0` through
`(-1/2, F(-1/2))` on `[-1, 1]`, which a convex increasing `F` does, then for three unit vectors
`∑_{j<l} F(c_jl) ≥ 3 F(-1/2)`. -/
theorem triangle_optimal (F : K → K) (m : K) (hm : 0 ≤ m)
    (hsupp : ∀ c, -1 ≤ c → c ≤ 1 → F (-(1/2)) + m*(c + 1/2) ≤ F c)
    (x1 y1 x2 y2 x3 y3 : K) (h1 : x1*x1 + y1*y1 = 1) (h2 : x2*x2 + y2*y2 = 1) (h3 : x3*x3 + y3*y3 = 1) :
    3 * F (-(1/2)) ≤ F (x1*x2 + y1*y2) + F (x1*x3 + y1*y3) + F (x2*x3 + y2*y3) := by
  obtain ⟨a1, a2⟩ := inner_bounds x1 y1 x2 y2 h1 h2
  obtain ⟨b1, b2⟩ := inner_bounds x1 y1 x3 y3 h1 h3
  obtain ⟨c1, c2⟩ := inner_bounds x2 y2 x3 y3 h2 h3
  have s := triangle_sum x1 y1 x2 y2 x3 y3 h1 h2 h3
  have e1 := hsupp _ a1 a2
  have e2 := hsupp _ b1 b2
  have e3 := hsupp _ c1 c2
  have : 0 ≤ m*((x1*x2 + y1*y2) + (x1*x3 + y1*y3) + (x2*x3 + y2*y3) + 3/2) := mul_nonneg hm (by linarith)
  linarith

/-- **configuration-theory.md §2, `n = 4`.**  Let `Π(c) = F(0) + F₁ c + a₂ c²` with `a₂ = F(-1) - F(0) + F₁`, the
Hermite interpolant of `F` at `-1` and, twice, at `0` when `F₁ = F'(0)`.  If `F₁ ≥ 0`, `a₂ ≥ 0` and `Π ≤ F` on
`[-1, 1]`, then for four unit vectors of the plane `∑_{j<l} F(c_jl) ≥ 4 F(0) + 2 F(-1)`. -/
theorem square_optimal (F : K → K) (F1 : K) (hF1 : 0 ≤ F1) (ha2 : 0 ≤ F (-1) - F 0 + F1)
    (hmin : ∀ c, -1 ≤ c → c ≤ 1 → F 0 + F1*c + (F (-1) - F 0 + F1)*c^2 ≤ F c)
    (x1 y1 x2 y2 x3 y3 x4 y4 : K) (h1 : x1*x1 + y1*y1 = 1) (h2 : x2*x2 + y2*y2 = 1)
    (h3 : x3*x3 + y3*y3 = 1) (h4 : x4*x4 + y4*y4 = 1) :
    4 * F 0 + 2 * F (-1) ≤ F (x1*x2 + y1*y2) + F (x1*x3 + y1*y3) + F (x1*x4 + y1*y4) + F (x2*x3 + y2*y3)
      + F (x2*x4 + y2*y4) + F (x3*x4 + y3*y4) := by
  obtain ⟨a1, a2⟩ := inner_bounds x1 y1 x2 y2 h1 h2
  obtain ⟨b1, b2⟩ := inner_bounds x1 y1 x3 y3 h1 h3
  obtain ⟨c1, c2⟩ := inner_bounds x1 y1 x4 y4 h1 h4
  obtain ⟨d1, d2⟩ := inner_bounds x2 y2 x3 y3 h2 h3
  obtain ⟨e1, e2⟩ := inner_bounds x2 y2 x4 y4 h2 h4
  obtain ⟨f1, f2⟩ := inner_bounds x3 y3 x4 y4 h3 h4
  have s := square_sum x1 y1 x2 y2 x3 y3 x4 y4 h1 h2 h3 h4
  have q := square_sum_sq x1 y1 x2 y2 x3 y3 x4 y4 h1 h2 h3 h4
  have m1 := hmin _ a1 a2
  have m2 := hmin _ b1 b2
  have m3 := hmin _ c1 c2
  have m4 := hmin _ d1 d2
  have m5 := hmin _ e1 e2
  have m6 := hmin _ f1 f2
  have t1 : 0 ≤ F1*((x1*x2 + y1*y2) + (x1*x3 + y1*y3) + (x1*x4 + y1*y4) + (x2*x3 + y2*y3) + (x2*x4 + y2*y4)
      + (x3*x4 + y3*y4) + 2) := mul_nonneg hF1 (by linarith)
  have t2 : 0 ≤ (F (-1) - F 0 + F1)*((x1*x2 + y1*y2)^2 + (x1*x3 + y1*y3)^2 + (x1*x4 + y1*y4)^2
      + (x2*x3 + y2*y3)^2 + (x2*x4 + y2*y4)^2 + (x3*x4 + y3*y4)^2 - 2) := mul_nonneg ha2 (by linarith)
  linarith

/-! ### Unit vectors in space, with weights -/

/-- report.md §4: `∑_{j<l} α_j α_l A_j·A_l = (|∑ α_j A_j|² - Q)/2 ≥ -Q/2` for three weighted unit vectors -/
theorem weighted_pairs3 (a1 a2 a3 x1 y1 z1 x2 y2 z2 x3 y3 z3 : K) (h1 : x1*x1 + y1*y1 + z1*z1 = 1)
    (h2 : x2*x2 + y2*y2 + z2*z2 = 1) (h3 : x3*x3 + y3*y3 + z3*z3 = 1) :
    -((a1*a1 + a2*a2 + a3*a3)/2) ≤ a1*a2*(x1*x2 + y1*y2 + z1*z2) + a1*a3*(x1*x3 + y1*y3 + z1*z3)
      + a2*a3*(x2*x3 + y2*y3 + z2*z3) := by
  have e : (a1*x1 + a2*x2 + a3*x3)^2 + (a1*y1 + a2*y2 + a3*y3)^2 + (a1*z1 + a2*z2 + a3*z3)^2
      = a1*a1*(x1*x1 + y1*y1 + z1*z1) + a2*a2*(x2*x2 + y2*y2 + z2*z2) + a3*a3*(x3*x3 + y3*y3 + z3*z3)
        + 2*(a1*a2*(x1*x2 + y1*y2 + z1*z2) + a1*a3*(x1*x3 + y1*y3 + z1*z3) + a2*a3*(x2*x3 + y2*y3 + z2*z3)) := by
    ring
  rw [h1, h2, h3] at e
  nlinarith [sq_nonneg (a1*x1 + a2*x2 + a3*x3), sq_nonneg (a1*y1 + a2*y2 + a3*y3),
    sq_nonneg (a1*z1 + a2*z2 + a3*z3)]

/-- the same for four weighted unit vectors -/
theorem weighted_pairs4 (a1 a2 a3 a4 x1 y1 z1 x2 y2 z2 x3 y3 z3 x4 y4 z4 : K) (h1 : x1*x1 + y1*y1 + z1*z1 = 1)
    (h2 : x2*x2 + y2*y2 + z2*z2 = 1) (h3 : x3*x3 + y3*y3 + z3*z3 = 1) (h4 : x4*x4 + y4*y4 + z4*z4 = 1) :
    -((a1*a1 + a2*a2 + a3*a3 + a4*a4)/2) ≤ a1*a2*(x1*x2 + y1*y2 + z1*z2) + a1*a3*(x1*x3 + y1*y3 + z1*z3)
      + a1*a4*(x1*x4 + y1*y4 + z1*z4) + a2*a3*(x2*x3 + y2*y3 + z2*z3) + a2*a4*(x2*x4 + y2*y4 + z2*z4)
      + a3*a4*(x3*x4 + y3*y4 + z3*z4) := by
  have e : (a1*x1 + a2*x2 + a3*x3 + a4*x4)^2 + (a1*y1 + a2*y2 + a3*y3 + a4*y4)^2
      + (a1*z1 + a2*z2 + a3*z3 + a4*z4)^2
      = a1*a1*(x1*x1 + y1*y1 + z1*z1) + a2*a2*(x2*x2 + y2*y2 + z2*z2) + a3*a3*(x3*x3 + y3*y3 + z3*z3)
        + a4*a4*(x4*x4 + y4*y4 + z4*z4)
        + 2*(a1*a2*(x1*x2 + y1*y2 + z1*z2) + a1*a3*(x1*x3 + y1*y3 + z1*z3) + a1*a4*(x1*x4 + y1*y4 + z1*z4)
          + a2*a3*(x2*x3 + y2*y3 + z2*z3) + a2*a4*(x2*x4 + y2*y4 + z2*z4) + a3*a4*(x3*x4 + y3*y4 + z3*z4)) := by
    ring
  rw [h1, h2, h3, h4] at e
  nlinarith [sq_nonneg (a1*x1 + a2*x2 + a3*x3 + a4*x4), sq_nonneg (a1*y1 + a2*y2 + a3*y3 + a4*y4),
    sq_nonneg (a1*z1 + a2*z2 + a3*z3 + a4*z4)]

/-- the inner product of two unit vectors of space lies in `[-1, 1]` -/
theorem inner_bounds3 (x1 y1 z1 x2 y2 z2 : K) (h1 : x1*x1 + y1*y1 + z1*z1 = 1) (h2 : x2*x2 + y2*y2 + z2*z2 = 1) :
    -1 ≤ x1*x2 + y1*y2 + z1*z2 ∧ x1*x2 + y1*y2 + z1*z2 ≤ 1 := by
  constructor
  · nlinarith [mul_self_nonneg (x1 + x2), mul_self_nonneg (y1 + y2), mul_self_nonneg (z1 + z2)]
  · nlinarith [mul_self_nonneg (x1 - x2), mul_self_nonneg (y1 - y2), mul_self_nonneg (z1 - z2)]

/-- **report.md §4, equal weights, p2.**  If `f` lies above a line of slope `m ≥ 0` through `(-1/3, f(-1/3))` on
`[-1, 1]`, which `t ↦ Li₂((1 + t)/2)` does, being convex and increasing, then for four unit vectors of space
`∑_{j<l} f(A_j·A_l) ≥ 6 f(-1/3)`, the value at the regular tetrahedron. -/
theorem tetrahedron_optimal (f : K → K) (m : K) (hm : 0 ≤ m)
    (hsupp : ∀ t, -1 ≤ t → t ≤ 1 → f (-(1/3)) + m*(t + 1/3) ≤ f t)
    (x1 y1 z1 x2 y2 z2 x3 y3 z3 x4 y4 z4 : K) (h1 : x1*x1 + y1*y1 + z1*z1 = 1)
    (h2 : x2*x2 + y2*y2 + z2*z2 = 1) (h3 : x3*x3 + y3*y3 + z3*z3 = 1) (h4 : x4*x4 + y4*y4 + z4*z4 = 1) :
    6 * f (-(1/3)) ≤ f (x1*x2 + y1*y2 + z1*z2) + f (x1*x3 + y1*y3 + z1*z3) + f (x1*x4 + y1*y4 + z1*z4)
      + f (x2*x3 + y2*y3 + z2*z3) + f (x2*x4 + y2*y4 + z2*z4) + f (x3*x4 + y3*y4 + z3*z4) := by
  obtain ⟨a1, a2⟩ := inner_bounds3 x1 y1 z1 x2 y2 z2 h1 h2
  obtain ⟨b1, b2⟩ := inner_bounds3 x1 y1 z1 x3 y3 z3 h1 h3
  obtain ⟨c1, c2⟩ := inner_bounds3 x1 y1 z1 x4 y4 z4 h1 h4
  obtain ⟨d1, d2⟩ := inner_bounds3 x2 y2 z2 x3 y3 z3 h2 h3
  obtain ⟨e1, e2⟩ := inner_bounds3 x2 y2 z2 x4 y4 z4 h2 h4
  obtain ⟨f1, f2⟩ := inner_bounds3 x3 y3 z3 x4 y4 z4 h3 h4
  have s := weighted_pairs4 1 1 1 1 x1 y1 z1 x2 y2 z2 x3 y3 z3 x4 y4 z4 h1 h2 h3 h4
  have m1 := hsupp _ a1 a2
  have m2 := hsupp _ b1 b2
  have m3 := hsupp _ c1 c2
  have m4 := hsupp _ d1 d2
  have m5 := hsupp _ e1 e2
  have m6 := hsupp _ f1 f2
  have : 0 ≤ m*((x1*x2 + y1*y2 + z1*z2) + (x1*x3 + y1*y3 + z1*z3) + (x1*x4 + y1*y4 + z1*z4)
      + (x2*x3 + y2*y3 + z2*z3) + (x2*x4 + y2*y4 + z2*z4) + (x3*x4 + y3*y4 + z3*z4) + 2) :=
    mul_nonneg hm (by linarith)
  linarith

/-- **report.md §4, equal weights, p3.**  The same for three unit vectors of space and a supporting line at
`-1/2`: `∑_{j<l} f(A_j·A_l) ≥ 3 f(-1/2)`, the value at an equilateral triangle on a great circle. -/
theorem great_triangle_optimal (f : K → K) (m : K) (hm : 0 ≤ m)
    (hsupp : ∀ t, -1 ≤ t → t ≤ 1 → f (-(1/2)) + m*(t + 1/2) ≤ f t)
    (x1 y1 z1 x2 y2 z2 x3 y3 z3 : K) (h1 : x1*x1 + y1*y1 + z1*z1 = 1) (h2 : x2*x2 + y2*y2 + z2*z2 = 1)
    (h3 : x3*x3 + y3*y3 + z3*z3 = 1) :
    3 * f (-(1/2)) ≤ f (x1*x2 + y1*y2 + z1*z2) + f (x1*x3 + y1*y3 + z1*z3) + f (x2*x3 + y2*y3 + z2*z3) := by
  obtain ⟨a1, a2⟩ := inner_bounds3 x1 y1 z1 x2 y2 z2 h1 h2
  obtain ⟨b1, b2⟩ := inner_bounds3 x1 y1 z1 x3 y3 z3 h1 h3
  obtain ⟨c1, c2⟩ := inner_bounds3 x2 y2 z2 x3 y3 z3 h2 h3
  have s := weighted_pairs3 1 1 1 x1 y1 z1 x2 y2 z2 x3 y3 z3 h1 h2 h3
  have m1 := hsupp _ a1 a2
  have m2 := hsupp _ b1 b2
  have m3 := hsupp _ c1 c2
  have : 0 ≤ m*((x1*x2 + y1*y2 + z1*z2) + (x1*x3 + y1*y3 + z1*z3) + (x2*x3 + y2*y3 + z2*z3) + 3/2) :=
    mul_nonneg hm (by linarith)
  linarith

/-- **report.md §4, across signatures**, for three cone points with weights of sum 2 (p3, p4, p6).  If
`L(x) ≥ x` at the three arguments, as `Li₂` on `[0, 1]`, then
`(1/2) ∑_{j<l} α_j α_l L((1 + A_j·A_l)/2) ≥ 1/2 - Q/4` with `Q = ∑ α_j²`. -/
theorem across_signatures3 (L : K → K) (a1 a2 a3 x1 y1 z1 x2 y2 z2 x3 y3 z3 : K) (ha1 : 0 ≤ a1) (ha2 : 0 ≤ a2)
    (ha3 : 0 ≤ a3) (hsum : a1 + a2 + a3 = 2) (h1 : x1*x1 + y1*y1 + z1*z1 = 1) (h2 : x2*x2 + y2*y2 + z2*z2 = 1)
    (h3 : x3*x3 + y3*y3 + z3*z3 = 1)
    (hL12 : (1 + (x1*x2 + y1*y2 + z1*z2))/2 ≤ L ((1 + (x1*x2 + y1*y2 + z1*z2))/2))
    (hL13 : (1 + (x1*x3 + y1*y3 + z1*z3))/2 ≤ L ((1 + (x1*x3 + y1*y3 + z1*z3))/2))
    (hL23 : (1 + (x2*x3 + y2*y3 + z2*z3))/2 ≤ L ((1 + (x2*x3 + y2*y3 + z2*z3))/2)) :
    1/2 - (a1*a1 + a2*a2 + a3*a3)/4 ≤ 1/2*(a1*a2*L ((1 + (x1*x2 + y1*y2 + z1*z2))/2)
      + a1*a3*L ((1 + (x1*x3 + y1*y3 + z1*z3))/2) + a2*a3*L ((1 + (x2*x3 + y2*y3 + z2*z3))/2)) := by
  have s := weighted_pairs3 a1 a2 a3 x1 y1 z1 x2 y2 z2 x3 y3 z3 h1 h2 h3
  have p12 := mul_le_mul_of_nonneg_left hL12 (mul_nonneg ha1 ha2)
  have p13 := mul_le_mul_of_nonneg_left hL13 (mul_nonneg ha1 ha3)
  have p23 := mul_le_mul_of_nonneg_left hL23 (mul_nonneg ha2 ha3)
  -- ∑_{j<l} α_j α_l = (4 - Q)/2
  have pairs : a1*a2 + a1*a3 + a2*a3 = (4 - (a1*a1 + a2*a2 + a3*a3))/2 := by
    have : (a1 + a2 + a3)^2 = 4 := by rw [hsum]; norm_num
    nlinarith
  nlinarith

#print axioms triangle_sum
#print axioms square_sum
#print axioms square_sum_sq
#print axioms triangle_optimal
#print axioms square_optimal
#print axioms weighted_pairs3
#print axioms weighted_pairs4
#print axioms tetrahedron_optimal
#print axioms great_triangle_optimal
#print axioms across_signatures3
