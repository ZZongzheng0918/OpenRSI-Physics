import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators

/-!
# Exact local sector before lifting (PC-5523)

In the real finite-dimensional channels of one element, testing
  Δ sym(g sᵀ) - s sᵀ
on x gives the scalar inequality in Sector. For Δ > 0 the matrix
is a positive multiple of the matrix in the paper. This single PSD
condition already enforces a common multiplier in the material interval.
No conclusion about rank-one recovery after moment relaxation is intended.
-/

namespace Shared

variable {ι : Type*} [Fintype ι]

/-- Quadratic-form definition of the local PSD condition, scaled by Δ. -/
def Sector (Δ : ℝ) (g s : ι → ℝ) : Prop :=
  ∀ x : ι → ℝ, (∑ i, x i * s i)^2 ≤ Δ * (∑ i, x i * g i) * (∑ i, x i * s i)

/-- Every test a e_i - b e_j, including the one-coordinate tests. -/
theorem twoCoordinates {Δ : ℝ} {g s : ι → ℝ} (h : Sector Δ g s)
    (i j : ι) (a b : ℝ) :
    (a * s i - b * s j)^2 ≤ Δ * (a * g i - b * g j) * (a * s i - b * s j) := by
  classical
  simpa [sub_mul, ite_mul, Finset.sum_sub_distrib] using
    h (fun k => (if k = i then a else 0) - (if k = j then b else 0))

private theorem vanish {a : ℝ} (h : a^2 ≤ 0) : a = 0 :=
  sq_eq_zero_iff.mp (le_antisymm h (sq_nonneg a))

/-- Exact common-scalar reconstruction, including g = 0 and empty index sets. -/
theorem sector_iff {Δ : ℝ} (hΔ : 0 < Δ) (g s : ι → ℝ) :
    Sector Δ g s ↔ ∃ d : ℝ, 0 ≤ d ∧ d ≤ Δ ∧ ∀ i, s i = d * g i := by
  constructor
  · intro h
    have coord (i : ι) : (s i)^2 ≤ Δ * g i * s i := by
      simpa using twoCoordinates h i i 1 0
    by_cases hg : ∀ i, g i = 0
    · refine ⟨0, le_rfl, hΔ.le, ?_⟩
      intro i
      rw [zero_mul]
      apply vanish
      simpa [hg i] using coord i
    obtain ⟨i, hi⟩ := not_forall.mp hg
    let d := s i / g i
    have ei : d * g i = s i := div_mul_cancel₀ _ hi
    have hd : d^2 ≤ Δ * d := by
      have hp := coord i
      rw [← ei] at hp
      by_contra! hb
      have hh := mul_pos (sub_pos.mpr hb) (sq_pos_of_ne_zero hi)
      nlinarith only [hh, hp]
    have hl : 0 ≤ d := by
      by_contra! hb
      have hh := mul_neg_of_pos_of_neg hΔ hb
      nlinarith only [hd, hh, sq_nonneg d]
    have hu : d ≤ Δ := by
      by_contra! hb
      have hh := mul_pos (sub_pos.mpr hb) (hΔ.trans hb)
      nlinarith only [hd, hh]
    refine ⟨d, hl, hu, ?_⟩
    intro j
    have hx := twoCoordinates h j i (g i) (g j)
    rw [mul_comm (g i) (g j), sub_self, mul_zero, zero_mul] at hx
    apply mul_left_cancel₀ hi
    calc
      g i * s j = g j * s i := sub_eq_zero.mp (vanish hx)
      _ = g i * (d * g j) := by rw [← ei]; ring
  · rintro ⟨d, hl, hu, hs⟩ x
    have hp : (∑ i, x i * s i) = d * (∑ i, x i * g i) := by
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro i _
      rw [hs i]
      ring
    rw [hp]
    have hh := mul_nonneg (mul_nonneg hl (sub_nonneg.mpr hu))
      (sq_nonneg (∑ i, x i * g i))
    nlinarith only [hh]

/-- Explicit entries of twice the scaled symmetric sector matrix. -/
def entry (Δ : ℝ) (g s : ι → ℝ) (i j : ι) : ℝ :=
  Δ * (g i * s j + s i * g j) - 2 * s i * s j

/-- Expand the full matrix quadratic form. -/
theorem matrixForm (Δ : ℝ) (g s x : ι → ℝ) :
    (∑ i, ∑ j, x i * entry Δ g s i j * x j) =
      2 * (Δ * (∑ i, x i * g i) * (∑ i, x i * s i) - (∑ i, x i * s i)^2) := by
  have ho (a b : ι → ℝ) :
      (∑ i, x i * a i) * (∑ j, x j * b j) =
      ∑ i, ∑ j, (x i * a i) * (x j * b j) := by
    rw [Finset.sum_mul]
    simp_rw [Finset.mul_sum]
  let G := ∑ i, x i * g i
  let S := ∑ i, x i * s i
  have alg : 2 * (Δ * G * S - S^2) = Δ * (G * S + S * G) - 2 * (S * S) := by ring
  dsimp [G, S] at alg
  rw [alg, ho, ho, ho]
  simp only [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  unfold entry
  ring

/-- The complete pre-lift local system, including the skew equations.
The entry matrix is 2Δ times the one in the manuscript. -/
theorem local_iff {Δ : ℝ} (hΔ : 0 < Δ) (g s : ι → ℝ) :
    ((∀ i j, g i * s j = s i * g j) ∧
      ∀ x : ι → ℝ, 0 ≤ ∑ i, ∑ j, x i * entry Δ g s i j * x j) ↔
    ∃ d : ℝ, 0 ≤ d ∧ d ≤ Δ ∧ ∀ i, s i = d * g i := by
  constructor
  · rintro ⟨_, hm⟩
    apply (sector_iff hΔ g s).mp
    intro x
    have h := hm x
    rw [matrixForm] at h
    linarith only [h]
  · intro h
    have hs := (sector_iff hΔ g s).mpr h
    obtain ⟨d, _, _, he⟩ := h
    constructor
    · intro i j
      rw [he i, he j]
      ring
    · intro x
      rw [matrixForm]
      exact mul_nonneg (by linarith) (sub_nonneg.mpr (hs x))

#print axioms twoCoordinates
#print axioms sector_iff
#print axioms matrixForm
#print axioms local_iff
end Shared
