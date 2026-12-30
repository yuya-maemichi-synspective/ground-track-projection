/-
Polynomial inequalities of the notes, over an arbitrary linearly ordered field.
Checked with Lean 4.37.0-rc2 and Mathlib (tactics linarith, nlinarith, positivity); see ../README.md.
-/
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity.Basic

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- two-ring-family.md §7: the cubic in the bound of the term across the rings -/
theorem cubic_pos (x : K) (h0 : 0 ≤ x) : 0 < x^3 + 13*x^2 - 7*x + 1 := by
  nlinarith [sq_nonneg (x - 7/26), pow_nonneg h0 3]

/-- two-ring-family.md §7: x(1-x)/(1+x)^3 ≤ 1/10 with the denominator cleared -/
theorem cross_term (x : K) (h0 : 0 ≤ x) : 10 * (x * (1 - x)) ≤ (1 + x)^3 := by
  nlinarith [cubic_pos x h0]

/-- classification.md §4: 2(1+x) + x^2 ≥ 1 -/
theorem mode_sum (x : K) : 1 ≤ 2*(1 + x) + x^2 := by nlinarith [sq_nonneg (x + 1)]

/-- two-ring-family.md §6: t' ≤ s for s^2 ≤ 1/2, as (1-c)(1-s^2(1+c)) ≥ 0 -/
theorem ordinate_slope (s c : K) (hc1 : c ≤ 1) (hs : s^2 ≤ 1/2) :
    0 ≤ (1 - c) * (1 - s^2*(1 + c)) := by
  apply mul_nonneg <;> nlinarith [sq_nonneg s]

/-- configuration-theory.md §2 (frame4_trace.smt2): trace 4 forces tr M^2 ≥ 8 -/
theorem frame4_trace (a b d : K) (h : a + d = 4) : 8 ≤ a*a + 2*b*b + d*d := by
  nlinarith [sq_nonneg (a - d), sq_nonneg b]

/-- two-ring-family.md §6: the lower bound of the integrand of V_s, denominators cleared -/
theorem v_lower (s R y : K) (hs0 : 0 < s) (hs1 : s < 1) (hR0 : 0 ≤ R) (hR : R ≤ s) (hy0 : 0 ≤ y) (hy : y ≤ s) :
    R*R*y*(1 - s^4) ≤ s*s*y*(1 - R*R*y*y) := by
  have h1 : 0 ≤ s*s - R*R := by nlinarith
  have h2 : 0 ≤ s*s - y*y := by nlinarith
  have h3 : 0 ≤ y * (R*R) * (s*s) := by positivity
  nlinarith [mul_nonneg hy0 h1, mul_nonneg h3 h2]

/-- configuration-theory.md §2, three unit vectors in the plane, the first being (1, 0); `smt/triangle3.smt2` -/
theorem triangle3 (x2 y2 x3 y3 : K) (h2 : x2*x2 + y2*y2 = 1) (h3 : x3*x3 + y3*y3 = 1) :
    -(3/2) ≤ (1*x2 + 0*y2) + (1*x3 + 0*y3) + (x2*x3 + y2*y3) := by
  nlinarith [sq_nonneg (1 + x2 + x3), sq_nonneg (y2 + y3)]

/-- configuration-theory.md §3; `smt/jppp.smt2` -/
theorem jppp (s : K) (h0 : 0 < s) (h1 : s ≤ 1) : 2*s*s*s < (1 + s)*(1 + s)*(1 + s) := by
  nlinarith [mul_pos h0 h0, mul_nonneg (mul_nonneg h0.le h0.le) (sub_nonneg.mpr h1)]

/-- occupancy-covariance-kernel.md §9, antipodal mixed derivative; `smt/antipodal.smt2` -/
theorem antipodal (p w e : K) (hw0 : 0 < w) (hw1 : w < 1) (he : (1 - p)*w ≤ e) :
    (p - w)*(p - w) + w*(1 - w) ≤ e - p*w + p*p ∧ 0 < e - p*w + p*p := by
  have h : (p - w)*(p - w) + w*(1 - w) ≤ e - p*w + p*p := by nlinarith
  exact ⟨h, by nlinarith [sq_nonneg (p - w), mul_pos hw0 (sub_pos.mpr hw1)]⟩

/-- kernel-diagonal.md §7, Bernstein coefficient B_0; `smt/b0.smt2` -/
theorem b0 (u r : K) (hu : 0 < u) (hr : 7/22 < r) : -(4*r*u) < 0 := by
  nlinarith [mul_pos hu (show (0:K) < r by linarith)]

/-- configuration-theory.md §6, the bound for the upper zero; `smt/gamma_upper_bound.smt2` -/
theorem gamma_upper_bound (h0 h2 q r : K) (a1 : 45/100 < h0) (a2 : h0 < 47/100) (b1 : 0 < h2)
    (b2 : h2 < 1/10) (hq : -4 < q) (hr : -2 < r) :
    21984/10000 < -(24*h0*h0) + 22*h0 + h2*q + r := by
  nlinarith [mul_pos (sub_pos.mpr a1) (sub_pos.mpr a2), mul_pos b1 (show (0:K) < q + 4 by linarith)]

/-- configuration-theory.md §6, sign of 3 π² s³ Γ on the lower bracket, with p for π; `smt/gamma_lower.smt2` -/
theorem gamma_lower (s p : K) (p1 : 314159/100000 < p) (p2 : p < 314160/100000)
    (s1 : 9/100 < s) (s2 : s < 10/100) :
    -(72*s) + 66*p*s*s + 3*p*(1 - 2*s*s)*(2*p*s - 2*s*s - 4) - 12*p*s*s*s*s + 8*p*s*s*s*s*s*s < 0 := by
  have hs : 0 < s := by linarith
  have hp : 0 < p := by linarith
  have ss : s*s < 1/100 := by nlinarith
  have ps : p*s < 31416/100000 := by nlinarith
  have a : 0 < 1 - 2*s*s := by linarith
  have a' : 98/100 < 1 - 2*s*s := by linarith
  have b : 2*p*s - 2*s*s - 4 < -337/100 := by nlinarith [mul_pos hs hs]
  have t2 : 66*p*s*s < 21/10 := by nlinarith [mul_pos hp hs, mul_pos hs hs]
  have pa : 3 < p*(1 - 2*s*s) := by nlinarith
  have t3 : 3*p*(1 - 2*s*s)*(2*p*s - 2*s*s - 4) < -30 := by nlinarith [mul_pos hp a]
  have s4 : 0 < s*s*s*s := by positivity
  have t5 : 8*p*s*s*s*s*s*s < 12*p*s*s*s*s := by nlinarith [mul_pos hp s4]
  linarith

/-- configuration-theory.md §6, sign of 3 π² s³ Γ on the upper bracket; `smt/gamma_upper.smt2` -/
theorem gamma_upper (s p : K) (p1 : 314159/100000 < p) (p2 : p < 314160/100000)
    (s1 : 69/100 < s) (s2 : s < 70/100) :
    0 < -(72*s) + 66*p*s*s + 3*p*(1 - 2*s*s)*(2*p*s - 2*s*s - 4) - 12*p*s*s*s*s + 8*p*s*s*s*s*s*s := by
  have hs : 0 < s := by linarith
  have hp : 0 < p := by linarith
  have ss1 : 4761/10000 < s*s := by nlinarith
  have ss2 : s*s < 49/100 := by nlinarith
  have t2 : 98 < 66*p*s*s := by nlinarith
  have a1 : 0 < 1 - 2*s*s := by linarith
  have a2 : 1 - 2*s*s < 5/100 := by linarith
  have ps : 2 < p*s := by nlinarith
  have b1 : -1 < 2*p*s - 2*s*s - 4 := by linarith
  have pa : p*(1 - 2*s*s) < 1/5 := by nlinarith
  have pa0 : 0 < p*(1 - 2*s*s) := mul_pos hp a1
  have t3 : -1 < 3*p*(1 - 2*s*s)*(2*p*s - 2*s*s - 4) := by nlinarith
  have s4 : s*s*s*s < 1/4 := by nlinarith [mul_pos hs hs]
  have t4 : 12*p*s*s*s*s < 10 := by nlinarith [mul_pos hs (mul_pos hs (mul_pos hs hs))]
  have t5 : 0 < 8*p*s*s*s*s*s*s := by positivity
  linarith

/-- configuration-theory.md §6, the grouped terms on the lower bracket; `smt/gamma_lower_terms.smt2` -/
theorem gamma_lower_terms (s p h0 h2 : K) (p1 : 314159/100000 < p) (p2 : p < 314160/100000)
    (s1 : 9/100 < s) (s2 : s < 10/100) (e0 : h0*p*s = 1) (e2 : h2*s*s = h0*(1 - 2*s*s)) :
    3 < h0 ∧ -(24*h0*h0) + 22*h0 < 0 ∧ 0 < h2 ∧ 2*p*s - 2*s*s - 4 < 0 ∧ -(12*s) + 8*s*s*s < 0 := by
  have hs : 0 < s := by linarith
  have hp : 0 < p := by linarith
  have ps0 : 0 < p*s := mul_pos hp hs
  have ps : p*s < 1/3 := by nlinarith
  have h03 : 3 < h0 := by
    by_contra h
    have : h0 ≤ 3 := not_lt.mp h
    nlinarith
  have ss : 0 < s*s := mul_pos hs hs
  have hh2 : 0 < h2 := by
    by_contra h
    have h' : h2 ≤ 0 := not_lt.mp h
    have hpos : 0 < h0*(1 - 2*s*s) := mul_pos (by linarith) (by nlinarith)
    nlinarith [mul_nonneg (neg_nonneg.mpr h') ss.le]
  refine ⟨h03, by nlinarith, hh2, by nlinarith, by nlinarith⟩

/-- configuration-theory.md §6, the premises of `gamma_upper_bound`; `smt/gamma_upper_premises.smt2` -/
theorem gamma_upper_premises (s p h0 h2 q r : K) (p1 : 314159/100000 < p) (p2 : p < 314160/100000)
    (s1 : 69/100 < s) (s2 : s < 70/100) (e0 : h0*p*s = 1) (e2 : h2*s*s = h0*(1 - 2*s*s))
    (eq : q = 2*p*s - 2*s*s - 4) (er : 3*p*r = -(12*s) + 8*s*s*s) :
    45/100 < h0 ∧ h0 < 47/100 ∧ 0 < h2 ∧ h2 < 1/10 ∧ -4 < q ∧ -2 < r := by
  have hs : 0 < s := by linarith
  have hp : 0 < p := by linarith
  have ps0 : 0 < p*s := mul_pos hp hs
  have ps1 : 2167/1000 < p*s := by nlinarith
  have ps2 : p*s < 22/10 := by nlinarith
  have ss0 : 0 < s*s := mul_pos hs hs
  have ss1 : 4761/10000 < s*s := by nlinarith
  have ss2 : s*s < 49/100 := by nlinarith
  have h0a : 45/100 < h0 := by
    by_contra h
    have : h0 ≤ 45/100 := not_lt.mp h
    nlinarith
  have h0b : h0 < 47/100 := by
    by_contra h
    have : 47/100 ≤ h0 := not_lt.mp h
    nlinarith
  have a1 : 0 < 1 - 2*s*s := by linarith
  have a2 : 1 - 2*s*s < 5/100 := by linarith
  have hpos : 0 < h0*(1 - 2*s*s) := mul_pos (by linarith) a1
  have hup : h0*(1 - 2*s*s) < 47/100*(5/100) := by nlinarith
  have hh2 : 0 < h2 := by
    by_contra h
    have h' : h2 ≤ 0 := not_lt.mp h
    nlinarith [mul_nonneg (neg_nonneg.mpr h') ss0.le]
  have hh2b : h2 < 1/10 := by
    by_contra h
    have h' : 1/10 ≤ h2 := not_lt.mp h
    nlinarith [mul_nonneg (sub_nonneg.mpr h') ss0.le]
  have hr : -2 < r := by
    by_contra h
    have h' : r ≤ -2 := not_lt.mp h
    nlinarith [mul_nonneg (neg_nonneg.mpr (show r + 2 ≤ 0 by linarith)) hp.le, mul_pos hs ss0]
  exact ⟨h0a, h0b, hh2, hh2b, by linarith, hr⟩

/-- kernel-diagonal.md §7, Bernstein coefficient B_1; `smt/b1.smt2` -/
theorem b1 (u v m r : K) (hu0 : 0 < u) (hv0 : 0 < v) (hu1 : u < 1) (hv1 : v < 1)
    (hr1 : 7/22 < r) (hr2 : r < 1/3) (hm1 : 2*r*u ≤ m) (hm2 : m ≤ u) :
    -(4*r*u) - 3/4*r*m*v*v + 1/8*(1 + m*m)*u*v < 0 := by
  have hr : 0 < r := by linarith
  have hm : 0 < m := by nlinarith [mul_pos hr hu0]
  have m2 : m*m < 1 := by nlinarith
  have t1 : 0 < r*m*v*v := by positivity
  have t2 : 14/11*u < 4*r*u := by nlinarith
  have uv : u*v < u := by nlinarith
  have t3 : (1 + m*m)*(u*v) < 2*u := by nlinarith [mul_pos hu0 hv0]
  nlinarith

/-- kernel-diagonal.md §7, Bernstein coefficient B_2; `smt/b2.smt2` -/
theorem b2 (u v m r : K) (hu0 : 0 < u) (hv0 : 0 < v) (hu1 : u < 1) (hv1 : v < 1)
    (huv : u*u + v*v = 1) (hr1 : 7/22 < r) (hr2 : r < 1/3) (hm1 : 2*r*u ≤ m) (hm2 : m ≤ u) :
    -(r*u*(19/6 - u*u/2)) - 3/2*r*m*v*v + 1/4*(1 + m*m)*u*v + m*v*(1/6 - u*u/3) < 0 := by
  have hr : 0 < r := by linarith
  have hm : 0 < m := by nlinarith [mul_pos hr hu0]
  have m2 : m*m < 1 := by nlinarith
  have uu : u*u < 1 := by nlinarith
  have t0 : 0 < r*m*v*v := by positivity
  have ru : 7/22*u < r*u := by nlinarith
  have t1 : 7/22*u*(8/3) < r*u*(19/6 - u*u/2) := by nlinarith [mul_pos hr hu0]
  have uv : u*v < u := by nlinarith
  have t3 : (1 + m*m)*(u*v) < 2*u := by nlinarith [mul_pos hu0 hv0]
  have mv : m*v < u := by nlinarith
  have mv0 : 0 < m*v := mul_pos hm hv0
  have t4 : m*v*(1/6 - u*u/3) ≤ u/6 := by nlinarith [mul_pos mv0 (mul_pos hu0 hu0)]
  nlinarith

/-- kernel-diagonal.md §7, B_3 / v for ω ≤ π/4; first case of `smt/b3.smt2` -/
theorem b3_low (u v m r : K) (hu0 : 0 < u) (hv0 : 0 < v)
    (huv : u*u + v*v = 1) (hr1 : 7/22 < r) (hr2 : r < 1/3) (hm1 : 2*r*u ≤ m) (hm2 : m ≤ u)
    (hlow : 2*u*u ≤ 1) :
    1/8*(1 + m*m)*u*(1 + u*u) + m*(1/2 - u*u) - r*v*(3/2*u + 3/4*m*(3 - u*u)) < 0 := by
  have hr : 0 < r := by linarith
  have hm : 0 < m := by nlinarith [mul_pos hr hu0]
  have hv : 7/10 < v := by nlinarith
  have mm : m*m ≤ 1/2 := by nlinarith
  have hN : 0 < 3/2*u + 3/4*m*(3 - u*u) := by nlinarith [mul_pos hm (show (0:K) < 3 - u*u by nlinarith)]
  have rv : 49/220 < r*v := by nlinarith
  have rvN : 49/220*(3/2*u + 3/4*m*(3 - u*u)) < r*v*(3/2*u + 3/4*m*(3 - u*u)) :=
    mul_lt_mul_of_pos_right rv hN
  have q : (1 + m*m)*(1 + u*u) ≤ 9/4 := by nlinarith [mul_nonneg (mul_self_nonneg m) (mul_self_nonneg u)]
  have t1 : 1/8*(1 + m*m)*u*(1 + u*u) ≤ 9/32*u := by nlinarith [mul_nonneg hu0.le (sub_nonneg.mpr q)]
  have t2 : m*(1/2 - u*u) - 49/220*(3/4*m*(3 - u*u)) ≤ 0 := by nlinarith [mul_nonneg hm.le (mul_self_nonneg u)]
  nlinarith

/-- auxiliary to `b3_high`: the part v ≤ 1/2, where m ≥ 1 - v is used -/
theorem b3_high_near (u v m r : K) (hu0 : 0 < u) (hv0 : 0 < v) (hu1 : u < 1) (hv1 : v < 1)
    (huv : u*u + v*v = 1) (hr1 : 7/22 < r) (hr2 : r < 1/3) (hm2 : m ≤ u)
    (hmh : 1 ≤ 2*m) (hmv : 1 - v ≤ m) (hv : v ≤ 1/2) :
    1/8*(1 + m*m)*u*(1 + u*u) + m*(1/2 - u*u) - r*v*(3/2*u + 3/4*m*(3 - u*u)) < 0 := by
  have hr : 0 < r := by linarith
  have hm : 0 < m := by linarith
  have e : u*u = 1 - v*v := by linarith
  have x3 : 0 ≤ 3 - u*u := by nlinarith
  have mm : m*m ≤ u*u := by nlinarith
  have t1 : 1/8*(1 + m*m)*u*(1 + u*u) ≤ 1/8*u*(1 + u*u)*(1 + u*u) := by
    have h := mul_le_mul_of_nonneg_left (show 1 + m*m ≤ 1 + u*u by linarith)
      (show (0:K) ≤ 1/8*u*(1 + u*u) by positivity)
    linarith
  have rv : 7/22*v < r*v := mul_lt_mul_of_pos_right hr1 hv0
  have rv0 : 0 ≤ r*v := (mul_pos hr hv0).le
  have vv : v*v ≤ 1/4 := by nlinarith
  have u1 : 1 - 3/5*(v*v) ≤ u := by
    by_contra h
    have h' : u < 1 - 3/5*(v*v) := not_le.mp h
    have h2 : u*u < (1 - 3/5*(v*v))*(1 - 3/5*(v*v)) := by nlinarith
    nlinarith [mul_nonneg (mul_self_nonneg v) (sub_nonneg.mpr vv)]
  have u2 : u ≤ 1 - v*v/2 := by
    by_contra h
    have h' : 1 - v*v/2 < u := not_le.mp h
    have h2 : (1 - v*v/2)*(1 - v*v/2) < u*u := by nlinarith
    nlinarith [mul_self_nonneg (v*v)]
  have e2 : 1 + u*u = 2 - v*v := by linarith
  have s1 : u*((2 - v*v)*(2 - v*v)) ≤ (1 - v*v/2)*((2 - v*v)*(2 - v*v)) :=
    mul_le_mul_of_nonneg_right u2 (mul_self_nonneg _)
  have t2 : m*(1/2 - u*u) ≤ (1 - v)*(v*v - 1/2) := by
    have h := mul_nonneg (sub_nonneg.mpr hmv) (show (0:K) ≤ u*u - 1/2 by linarith)
    have h3 : (1 - v)*(1/2 - u*u) = (1 - v)*(v*v - 1/2) := by rw [e]; ring
    linarith
  have x3e : 3 - u*u = 2 + v*v := by linarith
  have N1 : 3/2*(1 - 3/5*(v*v)) + 3/4*(1 - v)*(2 + v*v) ≤ 3/2*u + 3/4*m*(3 - u*u) := by
    have h := mul_le_mul_of_nonneg_right hmv x3
    rw [x3e] at h ⊢
    linarith
  have N0 : 0 < 3/2*(1 - 3/5*(v*v)) + 3/4*(1 - v)*(2 + v*v) := by
    have h := mul_nonneg (show (0:K) ≤ 1 - v by linarith) (show (0:K) ≤ 2 + v*v by positivity)
    linarith
  have rN : 7/22*v*(3/2*(1 - 3/5*(v*v)) + 3/4*(1 - v)*(2 + v*v)) < r*v*(3/2*u + 3/4*m*(3 - u*u)) :=
    lt_of_lt_of_le (mul_lt_mul_of_pos_right rv N0) (mul_le_mul_of_nonneg_left N1 rv0)
  have k1 : 0 ≤ v*(5/11 - 8/11*v) := mul_nonneg hv0.le (by linarith)
  have k2 : 0 ≤ v*v*v*(419/440 - 27/44*v) := mul_nonneg (by positivity) (by linarith)
  have k3 : 0 ≤ v^6/16 := div_nonneg (pow_nonneg hv0.le 6) (by norm_num)
  have fin : 1/8*((1 - v*v/2)*((2 - v*v)*(2 - v*v))) + (1 - v)*(v*v - 1/2)
      ≤ 7/22*v*(3/2*(1 - 3/5*(v*v)) + 3/4*(1 - v)*(2 + v*v)) := by linarith
  rw [e2] at t1 ⊢
  linarith

/-- auxiliary to `b3_high`: the part v ≥ 1/2, where m ≥ 1/2 is used -/
theorem b3_high_far (u v m r : K) (hu0 : 0 < u) (hv0 : 0 < v)
    (huv : u*u + v*v = 1) (hr1 : 7/22 < r) (hr2 : r < 1/3) (hm2 : m ≤ u)
    (hhigh : 1 ≤ 2*u*u) (hmh : 1 ≤ 2*m) (hv : 1/2 ≤ v) :
    1/8*(1 + m*m)*u*(1 + u*u) + m*(1/2 - u*u) - r*v*(3/2*u + 3/4*m*(3 - u*u)) < 0 := by
  have hr : 0 < r := by linarith
  have hm : 0 < m := by linarith
  have e : u*u = 1 - v*v := by linarith
  have x3 : 0 ≤ 3 - u*u := by nlinarith
  have mm : m*m ≤ u*u := by nlinarith
  have t1 : 1/8*(1 + m*m)*u*(1 + u*u) ≤ 1/8*u*(1 + u*u)*(1 + u*u) := by
    have h := mul_le_mul_of_nonneg_left (show 1 + m*m ≤ 1 + u*u by linarith)
      (show (0:K) ≤ 1/8*u*(1 + u*u) by positivity)
    linarith
  have rv : 7/22*v < r*v := mul_lt_mul_of_pos_right hr1 hv0
  have rv0 : 0 ≤ r*v := (mul_pos hr hv0).le
  have vq : 1/4 ≤ v*v := by
    have h := mul_self_le_mul_self (show (0:K) ≤ 1/2 by norm_num) hv
    linarith only [h]
  have uu : u*u ≤ 3/4 := by linarith only [vq, e]
  have u78 : u ≤ 7/8 := by
    by_contra h
    have h' : 7/8 < u := not_le.mp h
    have h2 : 7/8*(7/8) < u*u := mul_self_lt_mul_self (by norm_num) h'
    linarith only [h2, uu]
  have u7 : 7/10 ≤ u := by
    by_contra h
    have h' : u < 7/10 := not_le.mp h
    have h2 : u*u < 7/10*(7/10) := mul_self_lt_mul_self hu0.le h'
    linarith only [h2, hhigh]
  have t2 : m*(1/2 - u*u) ≤ 1/2*(1/2 - u*u) := by
    have h := mul_nonneg (show (0:K) ≤ m - 1/2 by linarith only [hmh]) (show (0:K) ≤ u*u - 1/2 by linarith only [hhigh])
    linarith only [h]
  have xx : (u*u)*(u*u) ≤ 5/4*(u*u) - 3/8 := by
    have h := mul_nonneg (show (0:K) ≤ u*u - 1/2 by linarith only [hhigh]) (show (0:K) ≤ 3/4 - u*u by linarith only [uu])
    linarith only [h]
  have s1 : u*((1 + u*u)*(1 + u*u)) ≤ 7/8*((1 + u*u)*(1 + u*u)) :=
    mul_le_mul_of_nonneg_right u78 (mul_self_nonneg _)
  have N1 : 303/160 ≤ 3/2*u + 3/4*m*(3 - u*u) := by
    have h := mul_nonneg (show (0:K) ≤ m - 1/2 by linarith only [hmh]) (show (0:K) ≤ 3 - u*u - 9/4 by linarith only [uu])
    linarith only [h, u7, uu, hmh]
  have rv2 : 7/44 < r*v := by
    have h := mul_nonneg (show (0:K) ≤ r - 7/22 by linarith only [hr1]) (show (0:K) ≤ v - 1/2 by linarith only [hv])
    linarith only [h, hr1, hv]
  have rN1 : 7/44*(303/160) < r*v*(303/160) := mul_lt_mul_of_pos_right rv2 (by norm_num)
  have rN2 : r*v*(303/160) ≤ r*v*(3/2*u + 3/4*m*(3 - u*u)) := mul_le_mul_of_nonneg_left N1 rv0
  linarith only [t1, t2, s1, xx, rN1, rN2, uu, hhigh]

/-- kernel-diagonal.md §7, B_3 / v for ω ≥ π/4; second case of `smt/b3.smt2` -/
theorem b3_high (u v m r : K) (hu0 : 0 < u) (hv0 : 0 < v) (hu1 : u < 1) (hv1 : v < 1)
    (huv : u*u + v*v = 1) (hr1 : 7/22 < r) (hr2 : r < 1/3) (hm2 : m ≤ u)
    (hhigh : 1 ≤ 2*u*u) (hmh : 1 ≤ 2*m) (hmv : 1 - v ≤ m) :
    1/8*(1 + m*m)*u*(1 + u*u) + m*(1/2 - u*u) - r*v*(3/2*u + 3/4*m*(3 - u*u)) < 0 := by
  rcases le_total v (1/2) with hv | hv
  · exact b3_high_near u v m r hu0 hv0 hu1 hv1 huv hr1 hr2 hm2 hmh hmv hv
  · exact b3_high_far u v m r hu0 hv0 huv hr1 hr2 hm2 hhigh hmh hv

/-- kernel-diagonal.md §7, 2 B_4 / v^3 for ω ≤ π/4; first case of `smt/b4.smt2` -/
theorem b4_low (u v m r : K) (hu0 : 0 < u) (hv0 : 0 < v) (hv1 : v < 1)
    (huv : u*u + v*v = 1) (hr1 : 7/22 < r) (hr2 : r < 1/3) (hm1 : 2*r*u ≤ m)
    (hlow : 4*m ≤ 3*u) :
    2*m - (1 + m*m)*u - 2*r*v*(3*m - u) < 0 := by
  have hr : 0 < r := by linarith
  have m0 : 7/11*u ≤ m := by nlinarith
  have sq : 2*(7/10*u)*m - (7/10*u)*(7/10*u) ≤ m*m := by nlinarith [sq_nonneg (m - 7/10*u)]
  have c1 : 0 < 3*m - u := by linarith
  have rv : 7/22*v*(3*m - u) < r*v*(3*m - u) := by nlinarith [mul_pos hv0 c1]
  have step : 2*m - (1 + m*m)*u - 2*r*v*(3*m - u)
      < 2*m - u - u*(2*(7/10*u)*m - (7/10*u)*(7/10*u)) - 2*(7/22*v*(3*m - u)) := by
    nlinarith [mul_nonneg hu0.le (sub_nonneg.mpr sq)]
  have e : u*u = 1 - v*v := by linarith
  have E1 : 1/2 - 14/25*(u*u) - 35/44*v < 0 := by rw [e]; nlinarith [mul_pos hv0 (sub_pos.mpr hv1)]
  have E2 : 3/11 - (98/110 - 49/100)*(u*u) - 7/11*v*(21/11 - 1) < 0 := by rw [e]; nlinarith [mul_pos hv0 (sub_pos.mpr hv1)]
  have lin : (3/4 - 7/11)*u*(2*m - u - u*(2*(7/10*u)*m - (7/10*u)*(7/10*u)) - 2*(7/22*v*(3*m - u)))
      = (m - 7/11*u)*(u*(1/2 - 14/25*(u*u) - 35/44*v)) + (3/4*u - m)*(u*(3/11 - (98/110 - 49/100)*(u*u) - 7/11*v*(21/11 - 1))) := by ring
  have r1 : (m - 7/11*u)*(u*(1/2 - 14/25*(u*u) - 35/44*v)) ≤ 0 :=
    mul_nonpos_of_nonneg_of_nonpos (by linarith) (mul_nonpos_of_nonneg_of_nonpos hu0.le E1.le)
  have r2 : (3/4*u - m)*(u*(3/11 - (98/110 - 49/100)*(u*u) - 7/11*v*(21/11 - 1))) ≤ 0 :=
    mul_nonpos_of_nonneg_of_nonpos (by linarith) (mul_nonpos_of_nonneg_of_nonpos hu0.le E2.le)
  have : (3/4 - 7/11)*u*(2*m - u - u*(2*(7/10*u)*m - (7/10*u)*(7/10*u)) - 2*(7/22*v*(3*m - u))) ≤ 0 := by
    rw [lin]; linarith
  nlinarith

/-- kernel-diagonal.md §7, 2 B_4 / v^3 for ω ≥ π/4; second case of `smt/b4.smt2` -/
theorem b4_high (u v m r : K) (hu0 : 0 < u) (hv0 : 0 < v)
    (huv : u*u + v*v = 1) (hr1 : 7/22 < r) (hr2 : r < 1/3) (hm1 : 2*r*u ≤ m) (hm2 : m ≤ u)
    (hmu : u*u ≤ 2*m*m) (hv : 2*v*v ≤ 1) :
    2*m - (1 + m*m)*u - 2*r*v*(3*m - u) < 0 := by
  have hr : 0 < r := by linarith
  have hm : 0 < m := by nlinarith [mul_pos hr hu0]
  have m7 : 7071/10000*u ≤ m := by
    by_contra h
    have h' : m < 7071/10000*u := not_le.mp h
    nlinarith [mul_pos hm hu0]
  have v7 : v < 7072/10000 := by nlinarith
  have A : 2*m - (1 + m*m)*u ≤ u*(v*v) := by
    have f : u*(v*v) - (2*m - (1 + m*m)*u) = (u - m)*(2 - u*u - u*m) := by
      have e : v*v = 1 - u*u := by linarith
      rw [e]; ring
    have : 0 ≤ (u - m)*(2 - u*u - u*m) := mul_nonneg (by linarith) (by nlinarith)
    linarith
  have c : 11213/10000*u ≤ 3*m - u := by linarith
  have rc : 7/11*(11213/10000*u) < 2*r*(3*m - u) := by nlinarith [mul_pos hr hu0]
  have fin : u*(v*v) < 2*r*v*(3*m - u) := by
    nlinarith [mul_pos hv0 hu0, mul_pos hv0 (sub_pos.mpr rc), mul_pos (mul_pos hv0 hu0) (sub_pos.mpr v7)]
  linarith

#print axioms cubic_pos
#print axioms cross_term
#print axioms mode_sum
#print axioms ordinate_slope
#print axioms frame4_trace
#print axioms v_lower
#print axioms triangle3
#print axioms jppp
#print axioms antipodal
#print axioms b0
#print axioms gamma_upper_bound
#print axioms gamma_lower
#print axioms gamma_upper
#print axioms gamma_lower_terms
#print axioms gamma_upper_premises
#print axioms b1
#print axioms b2
#print axioms b3_low
#print axioms b3_high_near
#print axioms b3_high_far
#print axioms b3_high
#print axioms b4_low
#print axioms b4_high
