/-
The algebraic steps of the lemmas of mercator-limit.md §4, §5 and §6 and of the lemma of mode-bounds.md §4, over an
arbitrary linearly ordered field.
Each theorem has the premises of one case of a file `smt/attainment_*.smt2` and, as its conclusion, the conjunction
of the statements whose negations that case asserts; see ../README.md.
-/
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Algebra.Order.Ring.Abs

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-! ### Shared steps on `T = artanh(s sin U)`, with `g = sin U`, `u = 1 - s²`, `den = 1 - s² g²` -/

/-- `u ≤ den` and `0 < u` from `|g| ≤ 1` and `s² < 1` -/
theorem den_ge (s g : K) (hg : g*g ≤ 1) (hs0 : 0 ≤ s) (hs1 : s*s < 1) :
    0 < 1 - s*s ∧ 1 - s*s ≤ 1 - s*s*g*g := by
  have h := mul_nonneg (mul_nonneg hs0 hs0) (sub_nonneg.mpr hg)
  exact ⟨by linarith, by nlinarith⟩

/-- for `0 < u ≤ d`: `u² ≤ d²` -/
theorem sq_le_of_le (u d : K) (hu : 0 < u) (hud : u ≤ d) : u*u ≤ d*d :=
  mul_self_le_mul_self hu.le hud

/-- `|d²T/dU²| ≤ s³ / u²` in polynomial form, for `1/2 ≤ s² < 1` and `|g| ≤ 1`;
second and fourth disjuncts on `d2T/dU2` of the first cases of `smt/attainment_three_band_779.smt2`,
`smt/attainment_four_band.smt2` and `smt/attainment_four_band_779.smt2` -/
theorem phase_curvature (s g : K) (hs0 : 0 < s) (hs1 : s*s < 1) (hhalf : 1 < 2*s*s) (hg1 : -1 ≤ g) (hg2 : g ≤ 1) :
    |2*s*s - 1 - s*s*g*g| ≤ s*s ∧
    |s*g*(2*s*s - 1 - s*s*g*g)| * (1 - s*s) * (1 - s*s) ≤ s*s*s*(1 - s*s*g*g)*(1 - s*s*g*g) := by
  have hgg : g*g ≤ 1 := by nlinarith
  have hgg0 : 0 ≤ g*g := mul_self_nonneg g
  have hss : 0 < s*s := mul_pos hs0 hs0
  obtain ⟨hu, hud⟩ := den_ge s g hgg hs0.le hs1
  have hsg : 0 ≤ s*s*(g*g) := mul_nonneg hss.le hgg0
  have hsg1 : s*s*(g*g) ≤ s*s := by nlinarith
  have h1 : |2*s*s - 1 - s*s*g*g| ≤ s*s := by
    rw [abs_le]; constructor <;> nlinarith
  refine ⟨h1, ?_⟩
  have hg' : |g| ≤ 1 := abs_le.mpr ⟨hg1, hg2⟩
  have habs : |s*g*(2*s*s - 1 - s*s*g*g)| ≤ s*(s*s) := by
    rw [abs_mul, abs_mul, abs_of_pos hs0]
    have : |g| * |2*s*s - 1 - s*s*g*g| ≤ 1 * (s*s) :=
      mul_le_mul hg' h1 (abs_nonneg _) (by norm_num)
    nlinarith [mul_le_mul_of_nonneg_left this hs0.le]
  have hsq := sq_le_of_le _ _ hu hud
  have hs3 : 0 ≤ s*(s*s) := (mul_pos hs0 hss).le
  calc |s*g*(2*s*s - 1 - s*s*g*g)| * (1 - s*s) * (1 - s*s)
      = |s*g*(2*s*s - 1 - s*s*g*g)| * ((1 - s*s) * (1 - s*s)) := by ring
    _ ≤ s*(s*s) * ((1 - s*s) * (1 - s*s)) := mul_le_mul_of_nonneg_right habs (mul_self_nonneg _)
    _ ≤ s*(s*s) * ((1 - s*s*g*g)*(1 - s*s*g*g)) := mul_le_mul_of_nonneg_left hsq hs3
    _ = s*s*s*(1 - s*s*g*g)*(1 - s*s*g*g) := by ring

/-! ### §4, bounds on `T` for `18/25 ≤ s ≤ 77/100`; `smt/attainment_track.smt2` -/

/-- `|dT/dU| ≤ 1 / (2 r)`: `den = r² + s² c² ≥ 2 s r |c|` -/
theorem track_slope (s g c r : K) (hgc : g*g + c*c = 1) (hrr : r*r = 1 - s*s) :
    2*s*r*|c| ≤ 1 - s*s*g*g := by
  have e1 : 1 - s*s*g*g = r*r + s*s*(c*c) := by
    have e : g*g = 1 - c*c := by linarith
    have e' : s*s*g*g = s*s*(g*g) := by ring
    rw [hrr, e', e]; ring
  have hcabs : |c| * |c| = c*c := abs_mul_abs_self c
  rw [e1, ← hcabs]
  have h := mul_self_nonneg (r - s*|c|)
  have e2 : (r - s*|c|)*(r - s*|c|) = r*r + s*s*(|c| * |c|) - 2*s*r*|c| := by ring
  linarith

/-- `|d²T/dU²| ≤ s / u + 2 s³ / u²`, from `2 s² - 1 - s² g² = -den + 2 s² c²` -/
theorem track_curvature (s g c : K) (hs0 : 0 < s) (hs1 : s*s < 1) (hgc : g*g + c*c = 1) :
    |s*g*(2*s*s - 1 - s*s*g*g)| * (1 - s*s) * (1 - s*s)
      ≤ (s*(1 - s*s) + 2*s*s*s) * (1 - s*s*g*g) * (1 - s*s*g*g) := by
  have hgg : g*g ≤ 1 := by linarith [mul_self_nonneg c]
  have hcc : c*c ≤ 1 := by linarith [mul_self_nonneg g]
  have hg' : |g| ≤ 1 := abs_le_one_iff_mul_self_le_one.mpr hgg
  obtain ⟨hu, hud⟩ := den_ge s g hgg hs0.le hs1
  have hsq := sq_le_of_le _ _ hu hud
  have hden0 : 0 < 1 - s*s*g*g := lt_of_lt_of_le hu hud
  have e2 : 2*s*s - 1 - s*s*g*g = -(1 - s*s*g*g) + 2*(s*s)*(c*c) := by
    have e : c*c = 1 - g*g := by linarith
    rw [e]; ring
  have hin : |2*s*s - 1 - s*s*g*g| ≤ (1 - s*s*g*g) + 2*(s*s) := by
    rw [e2, abs_le]
    have h2 : 0 ≤ 2*(s*s)*(c*c) := mul_nonneg (mul_nonneg (by norm_num) (mul_self_nonneg s)) (mul_self_nonneg c)
    have h3 : 2*(s*s)*(c*c) ≤ 2*(s*s) := by
      have := mul_le_mul_of_nonneg_left hcc (show (0:K) ≤ 2*(s*s) from mul_nonneg (by norm_num) (mul_self_nonneg s))
      linarith
    constructor <;> linarith
  have habs : |s*g*(2*s*s - 1 - s*s*g*g)| ≤ s*((1 - s*s*g*g) + 2*(s*s)) := by
    rw [abs_mul, abs_mul, abs_of_pos hs0]
    have : |g| * |2*s*s - 1 - s*s*g*g| ≤ 1 * ((1 - s*s*g*g) + 2*(s*s)) :=
      mul_le_mul hg' hin (abs_nonneg _) (by norm_num)
    have h := mul_le_mul_of_nonneg_left this hs0.le
    linarith
  have step1 : |s*g*(2*s*s - 1 - s*s*g*g)| * ((1 - s*s) * (1 - s*s))
      ≤ s*((1 - s*s*g*g) + 2*(s*s)) * ((1 - s*s) * (1 - s*s)) :=
    mul_le_mul_of_nonneg_right habs (mul_self_nonneg _)
  -- s den u² ≤ s u den²  and  2 s³ u² ≤ 2 s³ den²
  have p1 : s*(1 - s*s*g*g)*(1 - s*s)*(1 - s*s) ≤ s*(1 - s*s*g*g)*(1 - s*s)*(1 - s*s*g*g) :=
    mul_le_mul_of_nonneg_left hud (mul_nonneg (mul_nonneg hs0.le hden0.le) hu.le)
  have p2 : 2*(s*s*s)*((1 - s*s)*(1 - s*s)) ≤ 2*(s*s*s)*((1 - s*s*g*g)*(1 - s*s*g*g)) :=
    mul_le_mul_of_nonneg_left hsq (mul_nonneg (by norm_num) (mul_nonneg (mul_self_nonneg s) hs0.le))
  calc |s*g*(2*s*s - 1 - s*s*g*g)| * (1 - s*s) * (1 - s*s)
      = |s*g*(2*s*s - 1 - s*s*g*g)| * ((1 - s*s) * (1 - s*s)) := by ring
    _ ≤ s*((1 - s*s*g*g) + 2*(s*s)) * ((1 - s*s) * (1 - s*s)) := step1
    _ = s*(1 - s*s*g*g)*(1 - s*s)*(1 - s*s) + 2*(s*s*s)*((1 - s*s)*(1 - s*s)) := by ring
    _ ≤ s*(1 - s*s*g*g)*(1 - s*s)*(1 - s*s*g*g) + 2*(s*s*s)*((1 - s*s*g*g)*(1 - s*s*g*g)) := add_le_add p1 p2
    _ = (s*(1 - s*s) + 2*s*s*s) * (1 - s*s*g*g) * (1 - s*s*g*g) := by ring

/-- `|dT/ds| ≤ 1 / u` and `|d²T/ds²| ≤ 2 s / u²` -/
theorem track_inclination (s g : K) (hs0 : 0 < s) (hs1 : s*s < 1) (hgg : g*g ≤ 1) :
    |g| * (1 - s*s) ≤ 1 - s*s*g*g ∧
    |2*s*g*g*g| * (1 - s*s) * (1 - s*s) ≤ 2*s*(1 - s*s*g*g)*(1 - s*s*g*g) := by
  have hg' : |g| ≤ 1 := abs_le_one_iff_mul_self_le_one.mpr hgg
  obtain ⟨hu, hud⟩ := den_ge s g hgg hs0.le hs1
  have hsq := sq_le_of_le _ _ hu hud
  have c5 : |g| * (1 - s*s) ≤ 1 - s*s*g*g := by
    have := mul_le_mul_of_nonneg_right hg' hu.le
    linarith
  have hg3 : |2*s*g*g*g| ≤ 2*s := by
    have e : (2:K)*s*g*g*g = 2*s*(g*g*g) := by ring
    rw [e, abs_mul, abs_of_pos (by linarith : (0:K) < 2*s), abs_mul, abs_mul]
    have h1 : |g| * |g| ≤ 1 := by rw [abs_mul_abs_self]; exact hgg
    have h2 : |g| * |g| * |g| ≤ 1*1 := mul_le_mul h1 hg' (abs_nonneg _) (by norm_num)
    have h3 := mul_le_mul_of_nonneg_left h2 (show (0:K) ≤ 2*s by linarith)
    linarith
  refine ⟨c5, ?_⟩
  have h1 : |2*s*g*g*g| * ((1 - s*s) * (1 - s*s)) ≤ 2*s*((1 - s*s)*(1 - s*s)) :=
    mul_le_mul_of_nonneg_right hg3 (mul_self_nonneg _)
  have h2 : 2*s*((1 - s*s)*(1 - s*s)) ≤ 2*s*((1 - s*s*g*g)*(1 - s*s*g*g)) :=
    mul_le_mul_of_nonneg_left hsq (by linarith)
  calc |2*s*g*g*g| * (1 - s*s) * (1 - s*s) = |2*s*g*g*g| * ((1 - s*s) * (1 - s*s)) := by ring
    _ ≤ 2*s*((1 - s*s*g*g)*(1 - s*s*g*g)) := le_trans h1 h2
    _ = 2*s*(1 - s*s*g*g)*(1 - s*s*g*g) := by ring

/-- the numbers of the range `18/25 ≤ s ≤ 77/100` -/
theorem track_numbers (s r : K) (hs1 : 18/25 ≤ s) (hs2 : s ≤ 77/100) (hr : 0 < r) (hrr : r*r = 1 - s*s) :
    1 < 2*r ∧ s*(1 - s*s) + 2*s*s*s < 8*(1 - s*s)*(1 - s*s) ∧ 2 < 5*(1 - s*s) ∧
    2*s < 10*(1 - s*s)*(1 - s*s) ∧ 1 + s*s < 6*(1 - s*s)*s ∧ 2*(3 + s*s) < 100*(1 - s*s)*(1 - s*s) := by
  have hs0 : 0 < s := by linarith
  have hss1 : 324/625 ≤ s*s := by
    have := mul_self_le_mul_self (by norm_num : (0:K) ≤ 18/25) hs1
    norm_num at this; linarith
  have hss2 : s*s ≤ 5929/10000 := by
    have := mul_self_le_mul_self hs0.le hs2
    norm_num at this; linarith
  have hu1 : 4071/10000 ≤ 1 - s*s := by linarith
  have huu1 : 4071/10000*(4071/10000) ≤ (1 - s*s)*(1 - s*s) := mul_self_le_mul_self (by norm_num) hu1
  have hsss : s*s*s ≤ 5929/10000*(77/100) := mul_le_mul hss2 hs2 hs0.le (by norm_num)
  have hus : 4071/10000*(18/25) ≤ (1 - s*s)*s := mul_le_mul hu1 hs1 (by norm_num) (by linarith)
  have c2 : 1 < 2*r := by
    by_contra h
    have h' : 2*r ≤ 1 := not_lt.mp h
    have : r*r ≤ 1/2*(1/2) := mul_self_le_mul_self hr.le (by linarith)
    norm_num at this
    linarith
  norm_num at huu1 hsss hus
  exact ⟨c2, by linarith, by linarith, by linarith, by linarith, by linarith⟩

theorem attainment_track (s g c r : K) (hs1 : 18/25 ≤ s) (hs2 : s ≤ 77/100) (hgc : g*g + c*c = 1)
    (hr : 0 < r) (hrr : r*r = 1 - s*s) :
    2*s*r*|c| ≤ 1 - s*s*g*g ∧ 1 < 2*r ∧
    |s*g*(2*s*s - 1 - s*s*g*g)| * (1 - s*s) * (1 - s*s)
      ≤ (s*(1 - s*s) + 2*s*s*s) * (1 - s*s*g*g) * (1 - s*s*g*g) ∧
    s*(1 - s*s) + 2*s*s*s < 8*(1 - s*s)*(1 - s*s) ∧
    |g| * (1 - s*s) ≤ 1 - s*s*g*g ∧ 2 < 5*(1 - s*s) ∧
    |2*s*g*g*g| * (1 - s*s) * (1 - s*s) ≤ 2*s*(1 - s*s*g*g)*(1 - s*s*g*g) ∧
    2*s < 10*(1 - s*s)*(1 - s*s) ∧
    1 + s*s < 6*(1 - s*s)*s ∧ 2*(3 + s*s) < 100*(1 - s*s)*(1 - s*s) := by
  have hs0 : 0 < s := by linarith
  have hss : s*s < 1 := by
    have := mul_self_le_mul_self hs0.le hs2
    norm_num at this; linarith
  have hgg : g*g ≤ 1 := by linarith [mul_self_nonneg c]
  obtain ⟨n1, n2, n3, n4, n5, n6⟩ := track_numbers s r hs1 hs2 hr hrr
  obtain ⟨i1, i2⟩ := track_inclination s g hs0 hss hgg
  exact ⟨track_slope s g c r hgc hrr, n1, track_curvature s g c hs0 hss hgc, n2, i1, n3, i2, n4, n5, n6⟩

/-! ### §4, the constants 120 and 1100; `smt/attainment_two_cap.smt2` -/

/-- the harmonic sum to 40 -/
def h40 : K := 1/1 + 1/2 + 1/3 + 1/4 + 1/5 + 1/6 + 1/7 + 1/8 + 1/9 + 1/10 + 1/11 + 1/12 + 1/13 + 1/14 + 1/15
  + 1/16 + 1/17 + 1/18 + 1/19 + 1/20 + 1/21 + 1/22 + 1/23 + 1/24 + 1/25 + 1/26 + 1/27 + 1/28 + 1/29 + 1/30
  + 1/31 + 1/32 + 1/33 + 1/34 + 1/35 + 1/36 + 1/37 + 1/38 + 1/39 + 1/40

/-- the sum of the inverse squares to 40 -/
def z40 : K := 1/1 + 1/4 + 1/9 + 1/16 + 1/25 + 1/36 + 1/49 + 1/64 + 1/81 + 1/100 + 1/121 + 1/144 + 1/169 + 1/196
  + 1/225 + 1/256 + 1/289 + 1/324 + 1/361 + 1/400 + 1/441 + 1/484 + 1/529 + 1/576 + 1/625 + 1/676 + 1/729
  + 1/784 + 1/841 + 1/900 + 1/961 + 1/1024 + 1/1089 + 1/1156 + 1/1225 + 1/1296 + 1/1369 + 1/1444 + 1/1521
  + 1/1600

/-- the harmonic sum to 20 -/
def h20 : K := 1/1 + 1/2 + 1/3 + 1/4 + 1/5 + 1/6 + 1/7 + 1/8 + 1/9 + 1/10 + 1/11 + 1/12 + 1/13 + 1/14 + 1/15
  + 1/16 + 1/17 + 1/18 + 1/19 + 1/20

/-- the sum of the inverse squares to 20 -/
def z20 : K := 1/1 + 1/4 + 1/9 + 1/16 + 1/25 + 1/36 + 1/49 + 1/64 + 1/81 + 1/100 + 1/121 + 1/144 + 1/169 + 1/196
  + 1/225 + 1/256 + 1/289 + 1/324 + 1/361 + 1/400

theorem h40_lt : (h40 : K) < 43/10 := by unfold h40; norm_num
theorem h40_pos : (0 : K) < h40 := by unfold h40; norm_num
theorem z40_lt : (z40 : K) < 17/10 := by unfold z40; norm_num
theorem h20_lt : (h20 : K) < 36/10 := by unfold h20; norm_num
theorem h20_pos : (0 : K) < h20 := by unfold h20; norm_num
theorem z20_lt : (z20 : K) < 1597/1000 := by unfold z20; norm_num

theorem attainment_two_cap (ip n y1 y2 l1 l2 t1 t2 : K) (hip1 : 20/63 < ip) (hip2 : ip < 50/157) (hn : 1 ≤ n)
    (hy10 : 0 ≤ y1) (hy11 : y1 ≤ 1/2) (hy20 : 0 ≤ y2) (hy21 : y2 ≤ 1) (hl10 : 0 ≤ l1) (hl11 : l1 ≤ 6)
    (hl21 : l2 ≤ 100) (ht10 : 0 ≤ t1) (ht11 : t1 ≤ 5/2) (ht21 : t2 ≤ 10) :
    2*n*n + 8*(n*n + 8*n) + 16*n*ip = 8*n*n*(5/4 + 8/n + 2*ip/n) ∧
    (h40 : K) < 43/10 ∧
    50 + (8 + 2*ip)*(43/10) < 88 ∧
    2/16 + 8*(2 + ip/2) < 18 ∧
    50 + (8 + 2*ip)*h40 + 2/16 + 8*(2 + ip/2) ≤ 120 ∧
    l1*y1 ≤ 3 ∧
    l1*l1*y2 + l2*y1 ≤ 86 ∧
    (2*12*12 + 8*344)/8*(z40 : K) < 760 ∧
    2/4*2*t1 + t1 ≤ 5 ∧
    2/4*2*t2 + t1*t1 + t2 < 27 ∧
    (760 : K) + 2*25 + 8*27 ≤ 1100 := by
  have hn0 : n ≠ 0 := by linarith
  have c1 : 2*n*n + 8*(n*n + 8*n) + 16*n*ip = 8*n*n*(5/4 + 8/n + 2*ip/n) := by
    field_simp; ring
  have hh := h40_lt (K := K)
  have hh0 := h40_pos (K := K)
  have hz := z40_lt (K := K)
  have c5 : 50 + (8 + 2*ip)*h40 + 2/16 + 8*(2 + ip/2) ≤ 120 := by
    have : (8 + 2*ip)*h40 ≤ (8 + 2*(50/157))*(43/10) :=
      mul_le_mul (by linarith) hh.le hh0.le (by norm_num)
    nlinarith
  have c6 : l1*y1 ≤ 3 := by
    have : l1*y1 ≤ 6*(1/2) := mul_le_mul hl11 hy11 hy10 (by norm_num)
    linarith
  have c7 : l1*l1*y2 + l2*y1 ≤ 86 := by
    have h1 : l1*l1 ≤ 6*6 := mul_le_mul hl11 hl11 hl10 (by norm_num)
    have h2 : l1*l1*y2 ≤ 6*6*1 := mul_le_mul h1 hy21 hy20 (by norm_num)
    have h3 : l2*y1 ≤ 100*(1/2) := mul_le_mul hl21 hy11 hy10 (by norm_num)
    linarith
  have c10 : 2/4*2*t2 + t1*t1 + t2 < 27 := by
    have h1 : t1*t1 ≤ 5/2*(5/2) := mul_le_mul ht11 ht11 ht10 (by norm_num)
    linarith
  refine ⟨c1, hh, by linarith, by linarith, c5, c6, c7, by linarith, by linarith, c10, by norm_num⟩

/-! ### mode-bounds.md §4, the coupling of the first two modes; `smt/attainment_coupling.smt2` -/

/-- `|a² - w²| ≤ (R + |a|) |w - a|` for `|w| ≤ R`, squared, with `a = a1 + i a2`, `w = w1 + i w2`, `m = |a|` -/
theorem coupling_difference (a1 a2 w1 w2 m R : K) (hm : 0 ≤ m) (hma : m*m = a1*a1 + a2*a2) (hR : 0 ≤ R)
    (hw : w1*w1 + w2*w2 ≤ R*R) :
    (a1*a1 + w2*w2 - a2*a2 - w1*w1)*(a1*a1 + w2*w2 - a2*a2 - w1*w1) + (2*a1*a2 - 2*w1*w2)*(2*a1*a2 - 2*w1*w2)
      ≤ (R + m)*(R + m)*((w1 - a1)*(w1 - a1) + (w2 - a2)*(w2 - a2)) := by
  have fac : (a1*a1 + w2*w2 - a2*a2 - w1*w1)*(a1*a1 + w2*w2 - a2*a2 - w1*w1)
      + (2*a1*a2 - 2*w1*w2)*(2*a1*a2 - 2*w1*w2)
      = ((a1 + w1)*(a1 + w1) + (a2 + w2)*(a2 + w2)) * ((w1 - a1)*(w1 - a1) + (w2 - a2)*(w2 - a2)) := by ring
  -- Cauchy–Schwarz: a·w ≤ m R
  have cs : (a1*w1 + a2*w2)*(a1*w1 + a2*w2) ≤ (m*R)*(m*R) := by
    have h1 : (a1*w1 + a2*w2)*(a1*w1 + a2*w2) ≤ (a1*a1 + a2*a2)*(w1*w1 + w2*w2) := by
      nlinarith [mul_self_nonneg (a1*w2 - a2*w1)]
    have h2 : (a1*a1 + a2*a2)*(w1*w1 + w2*w2) ≤ (m*m)*(R*R) := by
      rw [← hma]; exact mul_le_mul_of_nonneg_left hw (mul_self_nonneg m)
    nlinarith
  have dot : a1*w1 + a2*w2 ≤ m*R := by
    by_contra h
    have h' : m*R < a1*w1 + a2*w2 := not_le.mp h
    have : (m*R)*(m*R) < (a1*w1 + a2*w2)*(a1*w1 + a2*w2) :=
      mul_self_lt_mul_self (mul_nonneg hm hR) h'
    linarith
  have sum : (a1 + w1)*(a1 + w1) + (a2 + w2)*(a2 + w2) ≤ (R + m)*(R + m) := by nlinarith
  rw [fac]
  exact mul_le_mul_of_nonneg_right sum (add_nonneg (mul_self_nonneg _) (mul_self_nonneg _))

/-- the Cauchy–Schwarz step, denominators cleared -/
theorem coupling_cauchy (A x y q1 q2 : K) :
    (A*x + y)*(A*x + y)*q1*q2 ≤ (A*A*q2 + q1)*(q1*x*x + q2*y*y) := by
  nlinarith [mul_self_nonneg (A*q2*y - q1*x)]

/-- `D ≤ A x + y` gives `q1 x² + q2 y² ≥ D² / (A² / q1 + 1 / q2)`, denominators cleared -/
theorem coupling_bound (A x y q1 q2 D : K) (hq1 : 0 < q1) (hq2 : 0 < q2) (hD0 : 0 ≤ D) (hD : D ≤ A*x + y) :
    D*D*q1*q2 ≤ (q1*x*x + q2*y*y)*(A*A*q2 + q1) := by
  have h1 : D*D ≤ (A*x + y)*(A*x + y) := mul_self_le_mul_self hD0 hD
  have h2 : D*D*(q1*q2) ≤ (A*x + y)*(A*x + y)*(q1*q2) := mul_le_mul_of_nonneg_right h1 (mul_pos hq1 hq2).le
  have h3 := coupling_cauchy A x y q1 q2
  nlinarith

/-! ### §5, the constants 80 and 1200; `smt/attainment_three_band.smt2` -/

theorem attainment_three_band (ip t1 t2 b : K) (hip1 : 20/63 < ip) (hip2 : ip < 50/157) (ht10 : 0 ≤ t1)
    (ht11 : t1 ≤ 5/2) (ht21 : t2 ≤ 10) (hb1 : b ≤ 103/100) :
    (h20 : K) < 36/10 ∧
    25 + (8 + 2*ip)*(36/10) < 57 ∧
    (57 : K) + 18 ≤ 80 ∧
    3/4*2*b + b/4 < 2 ∧
    b/4 + 1/2 < 2 ∧
    3/4*2*t1 + t1/4 + t1 < 7 ∧
    3/4*2*t2 + t2/4 + t1*t1 + t2 < 34 ∧
    (2 : K)*49 + 8*34 = 370 ∧
    (760 : K) + 370 ≤ 1200 := by
  have h1 : t1*t1 ≤ 5/2*(5/2) := mul_le_mul ht11 ht11 ht10 (by norm_num)
  exact ⟨h20_lt, by linarith, by norm_num, by linarith, by linarith, by linarith, by linarith, by norm_num,
    by norm_num⟩

/-! ### §5 and §6 for `77/100 ≤ s ≤ 779/1000`: the bounds on `T`;
first cases of `smt/attainment_three_band_779.smt2` and `smt/attainment_four_band_779.smt2` -/

theorem attainment_track_779 (s g r a b : K) (hs1 : 77/100 ≤ s) (hs2 : s ≤ 779/1000) (hg1 : -1 ≤ g) (hg2 : g ≤ 1)
    (hr : 0 < r) (hrr : r*r = 1 - s*s) (har : 2*a*r = 1) (hb : b*(1 - s*s)*(1 - s*s) = s*s*s) :
    a < 7975/10000 ∧ 0 < 2*s*s - 1 ∧ 2*s*s - 1 < s*s ∧
    |2*s*s - 1 - s*s*g*g| ≤ s*s ∧
    |s*g*(2*s*s - 1 - s*s*g*g)| * (1 - s*s) * (1 - s*s) ≤ s*s*s*(1 - s*s*g*g)*(1 - s*s*g*g) ∧
    b < 306/100 ∧
    1 < 255/100*(1 - s*s) ∧ 2*s < 101/10*(1 - s*s)*(1 - s*s) ∧
    1 + s*s < 525/100*(1 - s*s)*s ∧ 2*(3 + s*s) < 467/10*(1 - s*s)*(1 - s*s) := by
  have hs0 : 0 < s := by linarith
  have hss1 : 5929/10000 ≤ s*s := by nlinarith
  have hss2 : s*s ≤ 606841/1000000 := by nlinarith
  have hu1 : 393159/1000000 ≤ 1 - s*s := by linarith
  have hu2 : 1 - s*s ≤ 4071/10000 := by linarith
  have huu1 : 393159/1000000*(393159/1000000) ≤ (1 - s*s)*(1 - s*s) := mul_self_le_mul_self (by norm_num) hu1
  have huu2 : (1 - s*s)*(1 - s*s) ≤ 4071/10000*(4071/10000) := mul_self_le_mul_self (by linarith) hu2
  have hsss : s*s*s ≤ 606841/1000000*(779/1000) := by
    have := mul_le_mul hss2 hs2 hs0.le (by norm_num : (0:K) ≤ 606841/1000000)
    linarith
  obtain ⟨p1, p2⟩ := phase_curvature s g hs0 (by linarith) (by linarith) hg1 hg2
  have ca : a < 7975/10000 := by
    by_contra h
    have h' : 7975/10000 ≤ a := not_lt.mp h
    have h1 : 2*(7975/10000)*r ≤ 1 := by
      have := mul_le_mul_of_nonneg_right h' hr.le
      linarith
    have h2 : r ≤ 10000/15950 := by linarith
    have h3 : r*r ≤ 10000/15950*(10000/15950) := mul_self_le_mul_self hr.le h2
    rw [hrr] at h3
    norm_num at h3 hu1
    linarith
  have cb : b < 306/100 := by
    by_contra h
    have h' : 306/100 ≤ b := not_lt.mp h
    have h1 : 306/100*((1 - s*s)*(1 - s*s)) ≤ b*((1 - s*s)*(1 - s*s)) :=
      mul_le_mul_of_nonneg_right h' (mul_self_nonneg _)
    have h2 : b*((1 - s*s)*(1 - s*s)) = s*s*s := by rw [← hb]; ring
    norm_num at huu1 hsss
    linarith
  have c9 : 1 + s*s < 525/100*(1 - s*s)*s := by
    have q : 0 ≤ 525/100*(s*s + 779/1000*s + 779/1000*(779/1000)) + (s + 779/1000) - 525/100 := by linarith
    have h := mul_nonneg (sub_nonneg.mpr hs2) q
    have e : 525/100*(1 - s*s)*s - (1 + s*s)
        = (525/100*(1 - 779/1000*(779/1000))*(779/1000) - (1 + 779/1000*(779/1000)))
          + (779/1000 - s)*(525/100*(s*s + 779/1000*s + 779/1000*(779/1000)) + (s + 779/1000) - 525/100) := by
      ring
    have n : (0:K) < 525/100*(1 - 779/1000*(779/1000))*(779/1000) - (1 + 779/1000*(779/1000)) := by norm_num
    linarith
  refine ⟨ca, by linarith, by linarith, p1, p2, cb, by linarith, ?_, c9, ?_⟩
  · norm_num at huu1; linarith
  · norm_num at huu1; linarith

/-! ### §5, the constants 32 and 860; second case of `smt/attainment_three_band_779.smt2` -/

theorem attainment_three_band_779 (ip a b t1 t2 th : K) (hip1 : 20/63 < ip) (hip2 : ip < 50/157) (ha0 : 0 < a)
    (ha1 : a < 7975/10000) (hb1 : b < 306/100) (ht10 : 0 ≤ t1) (ht11 : t1 < 255/100)
    (ht20 : 0 ≤ t2) (ht21 : t2 < 101/10) (hth0 : 0 ≤ th) (hth1 : th ≤ 779/1000) :
    20*(5/4)*a*a + (b + 2*a*ip)*h20 < 288/10 ∧
    a*a/8 < 8/100 ∧
    2*(128/100)*(b/4) < 199/100 ∧
    256/100*a*ip < 67/100 ∧
    20*(5/4)*a*a + (b + 2*a*ip)*h20 + a*a/8 + 2*(128/100)*(b/4) + 256/100*a*ip < 32 ∧
    (2*12*12 + 8*344)/8*(z20 : K) < 607 ∧
    3/4*2*t1 + t1/4 + th*t1 < 65/10 ∧
    3/4*2*t2 + t2/4 + t1*t1 + th*t2 < 321/10 ∧
    (2 : K)*(65/10)*(65/10) + 2*(256/100)*(321/10) < 249 ∧
    2*(3/4*2*t1 + t1/4 + th*t1)*(3/4*2*t1 + t1/4 + th*t1)
      + 2*(256/100)*(3/4*2*t2 + t2/4 + t1*t1 + th*t2) < 249 ∧
    (607 : K) + 249 ≤ 860 := by
  have hh := h20_lt (K := K)
  have hh0 := h20_pos (K := K)
  have hz := z20_lt (K := K)
  have aa : a*a < 7975/10000*(7975/10000) := mul_self_lt_mul_self ha0.le ha1
  have aip : a*ip < 7975/10000*(50/157) := mul_lt_mul ha1 hip2.le (by linarith) (by norm_num)
  have aip0 : 0 < a*ip := mul_pos ha0 (by linarith)
  have bh : (b + 2*a*ip)*h20 ≤ (306/100 + 2*(7975/10000*(50/157)))*(36/10) :=
    mul_le_mul (by linarith) hh.le hh0.le (by norm_num)
  have c1 : 20*(5/4)*a*a + (b + 2*a*ip)*h20 < 288/10 := by
    norm_num at aa bh ⊢; linarith
  have c2 : a*a/8 < 8/100 := by norm_num at aa ⊢; linarith
  have c4 : 256/100*a*ip < 67/100 := by norm_num at aip ⊢; linarith
  have tt : t1*t1 ≤ 255/100*(255/100) := mul_self_le_mul_self ht10 ht11.le
  have tht1 : th*t1 ≤ 779/1000*(255/100) := mul_le_mul hth1 ht11.le ht10 (by norm_num)
  have tht2 : th*t2 ≤ 779/1000*(101/10) := mul_le_mul hth1 ht21.le ht20 (by norm_num)
  have f1 : 3/4*2*t1 + t1/4 + th*t1 < 65/10 := by norm_num at tht1 ⊢; linarith
  have f10 : 0 ≤ 3/4*2*t1 + t1/4 + th*t1 := by
    have := mul_nonneg hth0 ht10
    linarith
  have f2 : 3/4*2*t2 + t2/4 + t1*t1 + th*t2 < 321/10 := by norm_num at tt tht2 ⊢; linarith
  have f1sq : (3/4*2*t1 + t1/4 + th*t1)*(3/4*2*t1 + t1/4 + th*t1) ≤ 65/10*(65/10) :=
    mul_self_le_mul_self f10 f1.le
  refine ⟨c1, c2, by linarith, c4, by linarith, by linarith, f1, f2, by norm_num, ?_, by norm_num⟩
  norm_num at f1sq ⊢
  linarith

/-! ### §6, the constants 13 and 820 for `18/25 ≤ s ≤ 77/100`; `smt/attainment_four_band.smt2` -/

theorem attainment_four_band_track (s g r a b : K) (hs1 : 18/25 ≤ s) (hs2 : s ≤ 77/100) (hg1 : -1 ≤ g)
    (hg2 : g ≤ 1) (hr : 0 < r) (hrr : r*r = 1 - s*s) (har : 2*a*r = 1)
    (hb : b*(1 - s*s)*(1 - s*s) = s*s*s) :
    a < 7837/10000 ∧ 0 < 2*s*s - 1 ∧ 2*s*s - 1 < s*s ∧
    |2*s*s - 1 - s*s*g*g| ≤ s*s ∧
    |s*g*(2*s*s - 1 - s*s*g*g)| * (1 - s*s) * (1 - s*s) ≤ s*s*s*(1 - s*s*g*g)*(1 - s*s*g*g) ∧
    b < 276/100 ∧
    s < 19/10*(1 - s*s) ∧ 1 + 2*s*s < 14*(1 - s*s)*(1 - s*s) := by
  have hs0 : 0 < s := by linarith
  have hss1 : 324/625 ≤ s*s := by nlinarith
  have hss2 : s*s ≤ 5929/10000 := by nlinarith
  have hu1 : 4071/10000 ≤ 1 - s*s := by linarith
  have huu1 : 4071/10000*(4071/10000) ≤ (1 - s*s)*(1 - s*s) := mul_self_le_mul_self (by norm_num) hu1
  have hsss : s*s*s ≤ 5929/10000*(77/100) := by
    have := mul_le_mul hss2 hs2 hs0.le (by norm_num : (0:K) ≤ 5929/10000)
    linarith
  obtain ⟨p1, p2⟩ := phase_curvature s g hs0 (by linarith) (by linarith) hg1 hg2
  have ca : a < 7837/10000 := by
    by_contra h
    have h' : 7837/10000 ≤ a := not_lt.mp h
    have h1 : 2*(7837/10000)*r ≤ 1 := by
      have := mul_le_mul_of_nonneg_right h' hr.le
      linarith
    have h2 : r ≤ 10000/15674 := by linarith
    have h3 : r*r ≤ 10000/15674*(10000/15674) := mul_self_le_mul_self hr.le h2
    rw [hrr] at h3
    norm_num at h3 hu1
    linarith
  have cb : b < 276/100 := by
    by_contra h
    have h' : 276/100 ≤ b := not_lt.mp h
    have h1 : 276/100*((1 - s*s)*(1 - s*s)) ≤ b*((1 - s*s)*(1 - s*s)) :=
      mul_le_mul_of_nonneg_right h' (mul_self_nonneg _)
    have h2 : b*((1 - s*s)*(1 - s*s)) = s*s*s := by rw [← hb]; ring
    norm_num at huu1 hsss
    linarith
  refine ⟨ca, by linarith, by linarith, p1, p2, cb, by linarith, ?_⟩
  norm_num at huu1; linarith

theorem attainment_four_band (ip a b : K) (hip1 : 20/63 < ip) (hip2 : ip < 50/157) (ha0 : 0 < a)
    (ha1 : a < 7837/10000) (hb1 : b < 276/100) :
    5/4*a*a < 768/1000 ∧
    b + 2*a*ip < 326/100 ∧
    (4 : K)*(768/1000) + 326/100*(1 + 1/2 + 1/3 + 1/4) < 987/100 ∧
    a*a/8 < 8/100 ∧
    2*(13/10)*(b/4) < 180/100 ∧
    26/10*a*ip < 65/100 ∧
    (987 : K)/100 + 8/100 + 180/100 + 65/100 < 13 ∧
    (2*12*12 + 8*344)/8*((1 : K) + 1/4 + 1/9 + 1/16) < 542 ∧
    (5 : K) + 19/10 < 7 ∧
    (2 : K)*49 + 2*(26/10)*34 < 275 ∧
    (542 : K) + 275 ≤ 820 := by
  have aa : a*a < 7837/10000*(7837/10000) := mul_self_lt_mul_self ha0.le ha1
  have aip : a*ip < 7837/10000*(50/157) := mul_lt_mul ha1 hip2.le (by linarith) (by norm_num)
  refine ⟨?_, ?_, by norm_num, ?_, by linarith, ?_, by norm_num, by norm_num, by norm_num, by norm_num,
    by norm_num⟩
  · norm_num at aa ⊢; linarith
  · norm_num at aip ⊢; linarith
  · norm_num at aa ⊢; linarith
  · norm_num at aip ⊢; linarith

/-! ### §6, the constants 14 and 830 for `77/100 ≤ s ≤ 779/1000`;
second case of `smt/attainment_four_band_779.smt2` (the first case is `attainment_track_779`) -/

theorem attainment_four_band_779 (ip a b : K) (hip1 : 20/63 < ip) (hip2 : ip < 50/157) (ha0 : 0 < a)
    (ha1 : a < 7975/10000) (hb1 : b < 306/100) :
    5/4*a*a < 7951/10000 ∧
    b + 2*a*ip < 357/100 ∧
    (4 : K)*(7951/10000) + 357/100*(1 + 1/2 + 1/3 + 1/4) < 1062/100 ∧
    a*a/8 < 8/100 ∧
    2*(128/100)*(b/4) < 199/100 ∧
    256/100*a*ip < 67/100 ∧
    (1062 : K)/100 + 8/100 + 199/100 + 67/100 < 14 ∧
    (2*12*12 + 8*344)/8*((1 : K) + 1/4 + 1/9 + 1/16) < 542 ∧
    (2 : K)*(255/100) + 779/1000*(255/100) < 71/10 ∧
    (2 : K)*(101/10) + 255/100*(255/100) + 779/1000*(101/10) < 346/10 ∧
    (2 : K)*(71/10)*(71/10) + 2*(26/10)*(346/10) < 281 ∧
    (542 : K) + 281 ≤ 830 := by
  have aa : a*a < 7975/10000*(7975/10000) := mul_self_lt_mul_self ha0.le ha1
  have aip : a*ip < 7975/10000*(50/157) := mul_lt_mul ha1 hip2.le (by linarith) (by norm_num)
  refine ⟨?_, ?_, by norm_num, ?_, by linarith, ?_, by norm_num, by norm_num, by norm_num, by norm_num,
    by norm_num, by norm_num⟩
  · norm_num at aa ⊢; linarith
  · norm_num at aip ⊢; linarith
  · norm_num at aa ⊢; linarith
  · norm_num at aip ⊢; linarith

#print axioms attainment_track
#print axioms attainment_two_cap
#print axioms coupling_difference
#print axioms coupling_cauchy
#print axioms coupling_bound
#print axioms attainment_three_band
#print axioms attainment_track_779
#print axioms attainment_three_band_779
#print axioms attainment_four_band_track
#print axioms attainment_four_band
#print axioms attainment_four_band_779
