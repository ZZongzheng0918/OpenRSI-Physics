import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Recovering input parity from a lossy multiplexed detector

The model has `M` bins and efficiency `η`. A photon increases the occupied
bin count with probability `η * (1 - c/M)`. A loss or a collision leaves
the count unchanged. The cutoff `N ≤ M` keeps the last active denominator
strictly positive, including when `N = M`.
-/

open Finset

namespace Readout

noncomputable section

def click (M : ℕ) (η : ℝ) (c : ℕ) : ℝ := η * (1 - (c : ℝ) / M)

/-- Only the values through `N` enter the finite experiment. -/
structure Weights (M N : ℕ) (z : ℝ) (t : ℕ → ℝ) : Prop where
  init : t 0 = 1
  step : ∀ c < N, ((M : ℝ) - c) * t (c + 1) = (M * z - c) * t c

/-- Forward equations for a count process started at zero. -/
structure Occupancy (N : ℕ) (p : ℕ → ℝ) (μ : ℕ → ℕ → ℝ) : Prop where
  init : μ 0 0 = 1
  empty : ∀ c, μ 0 (c + 1) = 0
  stay : ∀ j < N, μ (j + 1) 0 = μ j 0 * (1 - p 0)
  next : ∀ j < N, ∀ c, μ (j + 1) (c + 1) =
    μ j (c + 1) * (1 - p (c + 1)) + μ j c * p c

variable {M N j c : ℕ} {η z : ℝ} {p t : ℕ → ℝ} {μ : ℕ → ℕ → ℝ}

def weight (M : ℕ) (z : ℝ) : ℕ → ℝ
  | 0 => 1
  | c + 1 => (M * z - c) * weight M z c / ((M : ℝ) - c)

theorem weight_spec (hNM : N ≤ M) (z : ℝ) : Weights M N z (weight M z) := by
  refine ⟨by rw [weight], ?_⟩
  intro c hc
  have h : (c : ℝ) < M := by exact_mod_cast hc.trans_le hNM
  rw [weight, mul_div_cancel₀ _ (sub_pos.mpr h).ne']

/-- Each incoming photon negates the conditional mean of the readout. -/
theorem local_parity (hNM : N ≤ M) (hη : 0 < η)
    (ht : Weights M N (1 - 2 / η) t) (hc : c < N) :
    (1 - click M η c) * t c + click M η c * t (c + 1) = -t c := by
  have hM : (0 : ℝ) < M := by exact_mod_cast Nat.zero_lt_of_lt (hc.trans_le hNM)
  calc
    _ = t c + η / M * (((M : ℝ) - c) * t (c + 1) - ((M : ℝ) - c) * t c) := by
      unfold click
      field_simp
      ring
    _ = -t c := by
      rw [ht.step c hc]
      field_simp
      ring

theorem support (h : Occupancy N p μ) (hj : j ≤ N) (hc : j < c) : μ j c = 0 := by
  induction j generalizing c with
  | zero =>
      cases c with
      | zero => exact (lt_irrefl _ hc).elim
      | succ c => exact h.empty c
  | succ j ih =>
      cases c with
      | zero => exact (Nat.not_lt_zero _ hc).elim
      | succ c =>
          have hj' := Nat.le_of_succ_le hj
          have hc' := Nat.lt_of_succ_lt_succ hc
          rw [h.next j hj c, ih hj' (Nat.lt_succ_of_lt hc'), ih hj' hc']
          ring

def mean (μ : ℕ → ℕ → ℝ) (t : ℕ → ℝ) (j : ℕ) : ℝ :=
  ∑ c ∈ range (j + 1), μ j c * t c

/-- Sum the forward equations against any readout, retaining the boundary at zero. -/
theorem mean_step (h : Occupancy N p μ) (hj : j < N) (t : ℕ → ℝ) :
    mean μ t (j + 1) =
      ∑ c ∈ range (j + 1), μ j c * ((1 - p c) * t c + p c * t (c + 1)) := by
  let A := fun c => μ j c * (1 - p c) * t c
  let B := fun c => μ j c * p c * t (c + 1)
  have hend : A (j + 1) = 0 := by
    dsimp [A]
    rw [support h hj.le (Nat.lt_succ_self j)]
    ring
  calc
    _ = (∑ c ∈ range (j + 1), (A (c + 1) + B c)) + A 0 := by
      unfold mean
      rw [sum_range_succ', h.stay j hj]
      congr 1
      apply sum_congr rfl
      intro c _
      rw [h.next j hj c, add_mul]
    _ = (∑ c ∈ range (j + 1), A c) + ∑ c ∈ range (j + 1), B c := by
      rw [sum_add_distrib, add_right_comm, ← sum_range_succ' A, sum_range_succ A,
        hend, add_zero]
    _ = _ := by
      rw [← sum_add_distrib]
      apply sum_congr rfl
      intro c _
      dsimp [A, B]
      ring

/-- Exact parity for every photon number through the cutoff, with loss included. -/
theorem parity (hNM : N ≤ M) (hη : 0 < η)
    (ht : Weights M N (1 - 2 / η) t) (h : Occupancy N (click M η) μ)
    (hj : j ≤ N) : mean μ t j = (-1 : ℝ) ^ j := by
  induction j with
  | zero => simp [mean, h.init, ht.init]
  | succ j ih =>
      rw [mean_step h hj]
      calc
        _ = -mean μ t j := by
          unfold mean
          rw [← sum_neg_distrib]
          apply sum_congr rfl
          intro c hc
          have hc' := Nat.lt_of_le_of_lt (Nat.le_of_lt_succ (mem_range.mp hc)) hj
          rw [local_parity hNM hη ht hc', mul_neg]
        _ = _ := by rw [ih (Nat.le_of_succ_le hj), pow_succ, mul_neg_one]

theorem normalized (h : Occupancy N p μ) (hj : j ≤ N) :
    mean μ (fun _ => 1) j = 1 := by
  induction j with
  | zero => simp [mean, h.init]
  | succ j ih =>
      rw [mean_step h hj]
      refine Eq.trans ?_ (ih (Nat.le_of_succ_le hj))
      unfold mean
      apply sum_congr rfl
      intro c _
      ring

/-- A uniform majorant for the ratio of consecutive absolute weights.
Using the last active denominator keeps the estimate finite at `N = M`. -/
def growth (M N : ℕ) (z : ℝ) : ℝ :=
  ((M : ℝ) * |z| + N) / ((M : ℝ) - N + 1)

theorem ratio_bound (hNM : N ≤ M) (hc : c < N) (z : ℝ) :
    |(M : ℝ) * z - c| / ((M : ℝ) - c) ≤ growth M N z := by
  have hcut : (N : ℝ) ≤ M := by exact_mod_cast hNM
  have hc' : (c : ℝ) + 1 ≤ N := by exact_mod_cast hc
  have hlow : 0 < (M : ℝ) - N + 1 := by linarith
  have hden : (M : ℝ) - N + 1 ≤ (M : ℝ) - c := by linarith
  have hnum : |(M : ℝ) * z - c| ≤ (M : ℝ) * |z| + N := by
    apply (abs_sub _ _).trans
    have hm : |(M : ℝ)| = M := abs_of_nonneg (Nat.cast_nonneg _)
    have he : |(c : ℝ)| = c := abs_of_nonneg (Nat.cast_nonneg _)
    rw [abs_mul, hm, he]
    linarith
  exact (div_le_div_of_nonneg_right hnum (hlow.le.trans hden)).trans
    (div_le_div_of_nonneg_left (by positivity) hlow hden)

theorem weight_bound (hNM : N ≤ M) (ht : Weights M N z t) (hc : c ≤ N) :
    |t c| ≤ growth M N z ^ c := by
  induction c with
  | zero => simp [ht.init]
  | succ c ih =>
      have hpos : 0 < (M : ℝ) - c := sub_pos.mpr (by exact_mod_cast Nat.lt_of_lt_of_le hc hNM)
      have hform : t (c + 1) = ((M : ℝ) * z - c) / ((M : ℝ) - c) * t c := by
        rw [div_mul_eq_mul_div, eq_div_iff hpos.ne', mul_comm]
        exact ht.step c hc
      rw [hform, abs_mul, abs_div, abs_of_pos hpos, pow_succ']
      have hb := ratio_bound hNM hc z
      exact mul_le_mul hb (ih (Nat.le_of_succ_le hc)) (abs_nonneg _)
        ((div_nonneg (abs_nonneg _) hpos.le).trans hb)

end

end Readout

#print axioms Readout.weight_spec
#print axioms Readout.local_parity
#print axioms Readout.support
#print axioms Readout.mean_step
#print axioms Readout.parity
#print axioms Readout.ratio_bound
#print axioms Readout.weight_bound
#print axioms Readout.normalized
