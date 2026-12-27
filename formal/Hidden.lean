import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-!
PC-014985.  Exact real arithmetic and the basin/hiddenness implication.
B is a predicate on phase space.  The two implications about B in
'hidden_iff' are consequences of the annulus argument in the paper.
No existence, uniqueness or limit theorem for ODEs is assumed to have
been formalized.
-/

namespace Hidden

noncomputable def energy (x v : ℝ) : ℝ := (x ^ 2 - 1) ^ 2 + v ^ 2 / 2
def damping (a μ E : ℝ) : ℝ := (E - a) ^ 2 - μ
def force (x : ℝ) : ℝ := 4 * x * (x ^ 2 - 1)

theorem dissipation (x v a μ b : ℝ) :
    force x * v + v * (-force x - b * v * damping a μ (energy x v))
      = -b * v ^ 2 * damping a μ (energy x v) := by ring

theorem equilibria (q : ℝ) : force q = 0 ↔ q = 0 ∨ q ^ 2 = 1 := by
  simp [force, mul_eq_zero, sub_eq_zero]

theorem signs {a μ t : ℝ} (ht : 0 < t) (hμ : t ^ 2 = μ) (E : ℝ) :
    (damping a μ E = 0 ↔ E = a - t ∨ E = a + t) ∧
    (damping a μ E < 0 ↔ a - t < E ∧ E < a + t) ∧
    (0 < damping a μ E ↔ E < a - t ∨ a + t < E) := by
  have hf : damping a μ E = (E - (a - t)) * (E - (a + t)) := by
    unfold damping
    rw [← hμ]
    ring
  rw [hf, mul_eq_zero, sub_eq_zero, sub_eq_zero, mul_neg_iff, mul_pos_iff]
  constructor
  · exact Iff.rfl
  constructor
  · constructor
    · rintro (⟨l, r⟩ | ⟨l, r⟩)
      · exact ⟨by linarith, by linarith⟩
      · linarith
    · rintro ⟨l, r⟩
      exact Or.inl ⟨by linarith, by linarith⟩
  · constructor
    · rintro (⟨l, r⟩ | ⟨l, r⟩)
      · exact Or.inr (by linarith)
      · exact Or.inl (by linarith)
    · rintro (l | r)
      · exact Or.inr ⟨by linarith, by linarith⟩
      · exact Or.inl ⟨by linarith, by linarith⟩

/-- Squared Euclidean radius is used as the positive neighborhood parameter. -/
def IsHidden (B : ℝ → ℝ → Prop) : Prop :=
  ∀ q : ℝ, force q = 0 → ∃ r : ℝ, 0 < r ∧
    ∀ x v : ℝ, (x - q) ^ 2 + v ^ 2 < r → ¬ B x v

theorem local_bound {q x v : ℝ} (he : force q = 0)
    (hd : (x - q) ^ 2 + v ^ 2 < 1) :
    energy x v ≤ 1 + 10 * ((x - q) ^ 2 + v ^ 2) := by
  have hq : q ^ 2 ≤ 1 := by
    rcases (equilibria q).mp he with h | h
    · rw [h]
      norm_num
    · exact h.le
  have hb : (x + q) ^ 2 ≤ 10 := by
    nlinarith [sq_nonneg (x - 3*q), sq_nonneg v]
  have hc : (x ^ 2 - 1) ^ 2 ≤ 1 + (x - q) ^ 2 * (x + q) ^ 2 := by
    rcases (equilibria q).mp he with h | h
    · rw [h]
      nlinarith [sq_nonneg x]
    · have hk : (x ^ 2 - 1) ^ 2 = (x - q) ^ 2 * (x + q) ^ 2 := by
        calc
          _ = (x ^ 2 - q ^ 2) ^ 2 := by rw [h]
          _ = _ := by ring
      linarith
  unfold energy
  nlinarith [mul_le_mul_of_nonneg_left hb (sq_nonneg (x - q)), sq_nonneg v]

/-- Lower exclusion and upper inclusion suffice, even for L ≤ 1 where
the behavior in the two wells need not be resolved. -/
theorem hidden_iff {B : ℝ → ℝ → Prop} {L : ℝ}
    (exclude : ∀ x v : ℝ, B x v → L < energy x v)
    (includeAbove : ∀ x v : ℝ, 1 < energy x v → L < energy x v → B x v) :
    IsHidden B ↔ 1 < L := by
  constructor
  · intro hh
    obtain ⟨r, hr, avoid⟩ := hh 0 ((equilibria 0).mpr (Or.inl rfl))
    let v := Real.sqrt (r / 2)
    have hv : v ^ 2 = r / 2 := Real.sq_sqrt (by linarith)
    have close : ((0 : ℝ) - 0) ^ 2 + v ^ 2 < r := by linarith
    have high : 1 < energy 0 v := by unfold energy; linarith
    by_contra! h
    exact avoid 0 v close (includeAbove 0 v high (lt_of_le_of_lt h high))
  · intro h q he
    refine ⟨min 1 ((L - 1) / 10), lt_min (by norm_num) (by linarith), ?_⟩
    intro x v hd hb
    obtain ⟨hl, hr⟩ := lt_min_iff.mp hd
    linarith [local_bound he hl, exclude x v hb]

/-- The test for two distinct roots above the saddle works at every real
parameter, including the fold and the critical level collision. -/
theorem window {a μ : ℝ} (ha : 1 < a) :
    (∃ L U : ℝ, 1 < L ∧ L < U ∧ damping a μ L = 0 ∧ damping a μ U = 0)
      ↔ 0 < μ ∧ μ < (a - 1) ^ 2 := by
  constructor
  · rintro ⟨L, U, hL, hU, dl, du⟩
    unfold damping at dl du
    have hz : (U - L) * (U + L - 2*a) = 0 := by nlinarith
    have hh := (mul_eq_zero.mp hz).resolve_left (ne_of_gt (sub_pos.mpr hU))
    have hla : 0 < a - L := by linarith
    constructor
    · nlinarith [mul_pos hla hla]
    · nlinarith [mul_pos (sub_pos.mpr hL) (show 0 < 2*a - 1 - L by linarith)]
  · rintro ⟨hm, hu⟩
    let t := Real.sqrt μ
    have ht : 0 < t := Real.sqrt_pos.mpr hm
    have hs : t ^ 2 = μ := Real.sq_sqrt hm.le
    have hl : 1 < a - t := by
      by_contra! h
      nlinarith [mul_nonneg (show 0 ≤ t - (a-1) by linarith)
        (show 0 ≤ t + (a-1) by linarith)]
    refine ⟨a - t, a + t, hl, by linarith, ?_, ?_⟩
    · exact (signs ht hs _).1.mpr (Or.inl rfl)
    · exact (signs ht hs _).1.mpr (Or.inr rfl)

/-- The parameter conclusion follows for a completely unspecified basin
predicate B, given only the two energy implications for its membership. -/
theorem hidden_range {a μ : ℝ} (ha : 1 < a) (hm : 0 < μ)
    {B : ℝ → ℝ → Prop}
    (exclude : ∀ x v : ℝ, B x v → a - Real.sqrt μ < energy x v)
    (includeAbove : ∀ x v : ℝ, 1 < energy x v →
      a - Real.sqrt μ < energy x v → B x v) :
    IsHidden B ↔ 0 < μ ∧ μ < (a - 1) ^ 2 := by
  rw [hidden_iff exclude includeAbove]
  have ht : 0 < Real.sqrt μ := Real.sqrt_pos.mpr hm
  have hs := Real.sq_sqrt hm.le
  constructor
  · intro hl
    refine (window ha).mp ⟨a - Real.sqrt μ, a + Real.sqrt μ, hl,
      by linarith, ?_, ?_⟩
    · exact (signs ht hs _).1.mpr (Or.inl rfl)
    · exact (signs ht hs _).1.mpr (Or.inr rfl)
  · rintro ⟨_, hu⟩
    by_contra! h
    nlinarith [mul_nonneg (show 0 ≤ Real.sqrt μ - (a-1) by linarith)
      (show 0 ≤ Real.sqrt μ + (a-1) by linarith)]

#print axioms hidden_range
#print axioms dissipation
#print axioms equilibria
#print axioms signs
#print axioms local_bound
#print axioms hidden_iff
#print axioms window

end Hidden
