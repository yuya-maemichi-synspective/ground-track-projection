/-
report.md §3.2 and §4: the signatures of cone points of a flat orbifold with the sphere as underlying space, and
the comparison of the four signatures under the area measure.

`signature_classification`: positive integers `e_j ≥ 2` with `∑ (1 - 1/e_j) = 2`, in nondecreasing order, are
2222, 333, 244 or 236.  The realization of the four signatures by the wallpaper groups p2, p3, p4, p6 is not part of
this file.
-/
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.IntervalCases
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Data.Rat.Cast.Order

/-- the angle defect of a cone point of order `e`, in units of `2π`: `α = 1 - 1/e` -/
def defect (e : ℕ) : ℚ := 1 - 1 / (e : ℚ)

/-- the orbifold Euler characteristic of the sphere with cone points of the orders in `l` -/
def chiOrb (l : List ℕ) : ℚ := 2 - (l.map defect).sum

theorem defect_ge_half {e : ℕ} (h : 2 ≤ e) : 1/2 ≤ defect e := by
  unfold defect
  have h2 : (2 : ℚ) ≤ e := by exact_mod_cast h
  have : 1 / (e : ℚ) ≤ 1 / 2 := one_div_le_one_div_of_le (by norm_num) h2
  linarith

theorem defect_lt_one {e : ℕ} (h : 2 ≤ e) : defect e < 1 := by
  unfold defect
  have h2 : (0 : ℚ) < e := by exact_mod_cast (by omega : 0 < e)
  have : 0 < 1 / (e : ℚ) := one_div_pos.mpr h2
  linarith

/-- `defect e = 1/2` only for `e = 2` -/
theorem defect_eq_half {e : ℕ} (h : 2 ≤ e) (hd : defect e ≤ 1/2) : e = 2 := by
  unfold defect at hd
  have h0 : (0 : ℚ) < e := by exact_mod_cast (by omega : 0 < e)
  have h1 : 1 / 2 ≤ 1 / (e : ℚ) := by linarith
  have h2 : (e : ℚ) ≤ 2 := by
    by_contra hc
    have hc' : (2 : ℚ) < e := not_le.mp hc
    have : 1 / (e : ℚ) < 1 / 2 := one_div_lt_one_div_of_lt (by norm_num) hc'
    linarith
  have : e ≤ 2 := by exact_mod_cast h2
  omega

/-- the sum of the defects lies between half the number of cone points and that number -/
theorem defect_sum_bounds (l : List ℕ) (h : ∀ e ∈ l, 2 ≤ e) :
    (l.length : ℚ) / 2 ≤ (l.map defect).sum ∧ (l.map defect).sum ≤ l.length ∧
    (l ≠ [] → (l.map defect).sum < l.length) := by
  induction l with
  | nil => simp
  | cons a t ih =>
    have ha : 2 ≤ a := h a (by simp)
    obtain ⟨i1, i2, _⟩ := ih (fun e he => h e (by simp [he]))
    have d1 := defect_ge_half ha
    have d2 := defect_lt_one ha
    simp only [List.map_cons, List.sum_cons, List.length_cons, Nat.cast_add, Nat.cast_one]
    refine ⟨by linarith, by linarith, fun _ => by linarith⟩

/-- three orders: `1/a + 1/b + 1/c = 1` with `2 ≤ a ≤ b ≤ c` -/
theorem three_orders (a b c : ℕ) (ha : 2 ≤ a) (hab : a ≤ b) (hbc : b ≤ c)
    (h : defect a + defect b + defect c = 2) :
    (a = 3 ∧ b = 3 ∧ c = 3) ∨ (a = 2 ∧ b = 4 ∧ c = 4) ∨ (a = 2 ∧ b = 3 ∧ c = 6) := by
  unfold defect at h
  have ha0 : (0 : ℚ) < a := by exact_mod_cast (by omega : 0 < a)
  have hb0 : (0 : ℚ) < b := by exact_mod_cast (by omega : 0 < b)
  have hc0 : (0 : ℚ) < c := by exact_mod_cast (by omega : 0 < c)
  have hab' : (a : ℚ) ≤ b := by exact_mod_cast hab
  have hbc' : (b : ℚ) ≤ c := by exact_mod_cast hbc
  have hsum : 1 / (a : ℚ) + 1 / b + 1 / c = 1 := by linarith
  have ib : 1 / (b : ℚ) ≤ 1 / a := one_div_le_one_div_of_le ha0 hab'
  have ic : 1 / (c : ℚ) ≤ 1 / b := one_div_le_one_div_of_le hb0 hbc'
  -- a ≤ 3
  have ha3 : a ≤ 3 := by
    have h1 : 1 ≤ 3 * (1 / (a : ℚ)) := by linarith
    have h2 : (a : ℚ) ≤ 3 := by
      have := mul_le_mul_of_nonneg_left h1 ha0.le
      have e : (a : ℚ) * (3 * (1 / a)) = 3 := by field_simp
      linarith
    exact_mod_cast h2
  have hpc : 0 < 1 / (c : ℚ) := one_div_pos.mpr hc0
  interval_cases a
  · -- a = 2: 1/b + 1/c = 1/2
    have hs2 : 1 / (b : ℚ) + 1 / c = 1 / 2 := by norm_num at hsum ⊢; linarith
    have hb4 : b ≤ 4 := by
      have h1 : 1 / 2 ≤ 2 * (1 / (b : ℚ)) := by linarith
      have h2 : (b : ℚ) ≤ 4 := by
        have := mul_le_mul_of_nonneg_left h1 hb0.le
        have e : (b : ℚ) * (2 * (1 / b)) = 2 := by field_simp
        linarith
      exact_mod_cast h2
    have hb3 : 3 ≤ b := by
      by_contra hc'
      have : b = 2 := by omega
      subst this
      norm_num at hs2
      linarith
    interval_cases b
    · -- b = 3: 1/c = 1/6
      right; right
      have : 1 / (c : ℚ) = 1 / 6 := by norm_num at hs2 ⊢; linarith
      have hc6 : (c : ℚ) = 6 := by
        field_simp at this
        linarith
      exact ⟨rfl, rfl, by exact_mod_cast hc6⟩
    · -- b = 4: 1/c = 1/4
      right; left
      have : 1 / (c : ℚ) = 1 / 4 := by norm_num at hs2 ⊢; linarith
      have hc4 : (c : ℚ) = 4 := by
        field_simp at this
        linarith
      exact ⟨rfl, rfl, by exact_mod_cast hc4⟩
  · -- a = 3: 1/b + 1/c = 2/3 with b ≥ 3
    left
    have hs3 : 1 / (b : ℚ) + 1 / c = 2 / 3 := by norm_num at hsum ⊢; linarith
    have hb3 : b ≤ 3 := by
      have h1 : 2 / 3 ≤ 2 * (1 / (b : ℚ)) := by linarith
      have h2 : (b : ℚ) ≤ 3 := by
        have := mul_le_mul_of_nonneg_left h1 hb0.le
        have e : (b : ℚ) * (2 * (1 / b)) = 2 := by field_simp
        linarith
      exact_mod_cast h2
    have hb : b = 3 := by omega
    subst hb
    have : 1 / (c : ℚ) = 1 / 3 := by norm_num at hs3 ⊢; linarith
    have hc3 : (c : ℚ) = 3 := by
      field_simp at this
      linarith
    exact ⟨rfl, rfl, by exact_mod_cast hc3⟩

/-- **The signatures of a flat orbifold on the sphere.**  Orders `e_j ≥ 2` in nondecreasing order with vanishing
orbifold Euler characteristic, `2 - ∑ (1 - 1/e_j) = 0`, are 2222, 333, 244 or 236. -/
theorem signature_classification (l : List ℕ) (h2 : ∀ e ∈ l, 2 ≤ e) (hs : l.Pairwise (· ≤ ·))
    (hchi : chiOrb l = 0) :
    l = [2, 2, 2, 2] ∨ l = [3, 3, 3] ∨ l = [2, 4, 4] ∨ l = [2, 3, 6] := by
  unfold chiOrb at hchi
  have hsum : (l.map defect).sum = 2 := by linarith
  obtain ⟨i1, i2, i3⟩ := defect_sum_bounds l h2
  rw [hsum] at i1 i2
  have hlen4 : l.length ≤ 4 := by
    have : (l.length : ℚ) ≤ 4 := by linarith
    exact_mod_cast this
  have hlen3 : 3 ≤ l.length := by
    by_contra hc
    have hne : l ≠ [] := by
      rintro rfl
      simp at hsum
    have := i3 hne
    rw [hsum] at this
    have h' : (l.length : ℚ) ≤ 2 := by
      have : l.length ≤ 2 := by omega
      exact_mod_cast this
    linarith
  match l, h2, hs, hsum, hlen3, hlen4 with
  | [a, b, c], h2, hs, hsum, _, _ =>
    have ha : 2 ≤ a := h2 a (by simp)
    simp only [List.pairwise_cons, List.mem_cons, forall_eq_or_imp, List.not_mem_nil, false_imp_iff,
      imp_true_iff, List.Pairwise.nil, and_true] at hs
    simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, add_zero] at hsum
    have := three_orders a b c ha hs.1.1 hs.2 (by linarith)
    rcases this with ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ <;> simp
  | [a, b, c, d], h2, hs, hsum, _, _ =>
    have ha : 2 ≤ a := h2 a (by simp)
    have hb : 2 ≤ b := h2 b (by simp)
    have hc : 2 ≤ c := h2 c (by simp)
    have hd : 2 ≤ d := h2 d (by simp)
    simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, add_zero] at hsum
    have da := defect_ge_half ha
    have db := defect_ge_half hb
    have dc := defect_ge_half hc
    have dd := defect_ge_half hd
    have ea := defect_eq_half ha (by linarith)
    have eb := defect_eq_half hb (by linarith)
    have ec := defect_eq_half hc (by linarith)
    have ed := defect_eq_half hd (by linarith)
    subst ea eb ec ed
    simp

/-- each of the four signatures has vanishing orbifold Euler characteristic -/
theorem signatures_flat :
    chiOrb [2, 2, 2, 2] = 0 ∧ chiOrb [3, 3, 3] = 0 ∧ chiOrb [2, 4, 4] = 0 ∧ chiOrb [2, 3, 6] = 0 := by
  unfold chiOrb defect
  refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

/-- the sum of the squared defects of a signature, `Q = ∑ α_j²` of report.md §4 -/
def Q (l : List ℕ) : ℚ := (l.map fun e => defect e ^ 2).sum

/-- the column `Q` of the table of report.md §4 -/
theorem Q_values : Q [2, 2, 2, 2] = 1 ∧ Q [3, 3, 3] = 4/3 ∧ Q [2, 4, 4] = 11/8 ∧ Q [2, 3, 6] = 25/18 := by
  unfold Q defect
  refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

section area
variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- report.md §4: with `p` for `π`, the upper bound `41/32 - π²/8` of the squared p2 minimum lies below the lower
bound `3/2 - π²/6 + (π²/24 - 1/4) Q` of every configuration with `Q ≥ 4/3`, as soon as `π² > 33/4`.  For `Q = 4/3`
the lower bound is `7/6 - π²/9`, and the comparison is equivalent to `π² > 33/4`. -/
theorem signature_gap (p q : K) (hp : 33/4 < p*p) (hq : 4/3 ≤ q) :
    41/32 - p*p/8 < 3/2 - p*p/6 + (p*p/24 - 1/4)*q := by
  have h1 : 0 < p*p/24 - 1/4 := by linarith
  have h2 : (p*p/24 - 1/4)*(4/3) ≤ (p*p/24 - 1/4)*q := mul_le_mul_of_nonneg_left hq h1.le
  linarith

theorem signature_gap_iff (p : K) : 33/4 < p*p ↔ 41/32 - p*p/8 < 7/6 - p*p/9 := by
  constructor <;> intro h <;> linarith

/-- the lower bound at `Q = 4/3` is `7/6 - π²/9` -/
theorem p3_bound (p : K) : 3/2 - p*p/6 + (p*p/24 - 1/4)*(4/3) = 7/6 - p*p/9 := by ring

/-- `Li₂(1/3) ≤ 3/8` in finite form: `1/3 + (1/4) ∑_{m ≥ 2} 3^{-m}` with the geometric sum `(1/9) / (1 - 1/3)` -/
theorem dilog_third_bound : (1 : K)/3 + 1/4 * ((1/9) / (1 - 1/3)) = 3/8 := by norm_num

/-- the squared p2 minimum `1 - π²/8 + (3/4) Li₂(1/3)` with `Li₂(1/3) ≤ 3/8` is at most `41/32 - π²/8` -/
theorem p2_minimum_bound (p L : K) (hL : L ≤ 3/8) : 1 - p*p/8 + 3/4*L ≤ 41/32 - p*p/8 := by linarith

end area

#print axioms signature_classification
#print axioms signatures_flat
#print axioms Q_values
#print axioms signature_gap
#print axioms signature_gap_iff
#print axioms p3_bound
#print axioms dilog_third_bound
#print axioms p2_minimum_bound
