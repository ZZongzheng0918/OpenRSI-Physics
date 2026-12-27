import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
# A strict facet test for lifted graph inequalities
After removing both directions of the tested edge, R is the remaining
arc relation, w its lengths and d a shortest-distance potential from a.
-/
namespace TripletFacets

variable {V : Type*}

def Strict (R : V → V → Prop) (w : V → V → ℝ) (x : V → ℝ) : Prop :=
  ∀ i j, R i j → x j - x i < w i j

def Weak (R : V → V → Prop) (w : V → V → ℝ) (x : V → ℝ) : Prop :=
  ∀ i j, R i j → x j - x i ≤ w i j

/-- Nonempty directed walk with its total length. -/
inductive PathCost (R : V → V → Prop) (w : V → V → ℝ) : V → V → ℝ → Prop
  | one {i j} (e : R i j) : PathCost R w i j (w i j)
  | cons {i j k t} (e : R i j) (p : PathCost R w j k t) :
      PathCost R w i k (w i j + t)

variable {R : V → V → Prop} {w : V → V → ℝ} {a b : V} {c : ℝ}

theorem path_bound {x : V → ℝ} (h : Strict R w x)
    {t : ℝ} (p : PathCost R w a b t) : x b - x a < t := by
  induction p with
  | one e => exact h _ _ e
  | cons e _ ih => linarith [h _ _ e]

/-- A weak potential attaining a path cost proves that path shortest. -/
theorem wall_iff {x₀ d : V → ℝ} (h₀ : Strict R w x₀)
    (inside : x₀ b - x₀ a < c) (hd : Weak R w d)
    (hp : PathCost R w a b (d b - d a)) :
    (∃ x, Strict R w x ∧ x b - x a = c) ↔ c < d b - d a := by
  constructor
  · rintro ⟨x,hx,heq⟩
    exact heq ▸ path_bound hx hp
  · intro h
    let A := d b - d a - c
    let B := c - (x₀ b - x₀ a)
    have ha : 0 < A := sub_pos.mpr h
    have hb : 0 < B := sub_pos.mpr inside
    have hp' : 0 < A + B := add_pos ha hb
    let x := fun i => (A * x₀ i + B * d i) / (A + B)
    refine ⟨x, ?_, ?_⟩
    · intro i j e
      unfold x
      rw [← sub_div, div_lt_iff₀ hp']
      have h1 := mul_lt_mul_of_pos_left (h₀ i j e) ha
      have h2 := mul_le_mul_of_nonneg_left (hd i j e) hb.le
      linarith
    · unfold x
      rw [← sub_div, div_eq_iff hp'.ne']
      unfold A B
      ring

theorem no_wall_iff {x₀ d₁ d₀ : V → ℝ} (h₀ : Strict R w x₀)
    (hpos : 0 < x₀ b - x₀ a) (hone : x₀ b - x₀ a < 1)
    (h1 : Weak R w d₁) (h0 : Weak R w d₀)
    (p1 : PathCost R w a b (d₁ b - d₁ a))
    (p0 : PathCost R w b a (d₀ a - d₀ b)) :
    (¬ (∃ x, Strict R w x ∧ x b - x a = 1) ∧
      ¬ (∃ x, Strict R w x ∧ x a - x b = 0)) ↔
      d₁ b - d₁ a ≤ 1 ∧ d₀ a - d₀ b ≤ 0 := by
  have hneg : x₀ a - x₀ b < 0 := by linarith
  rw [wall_iff h₀ hone h1 p1, wall_iff h₀ hneg h0 p0, not_lt, not_lt]

end TripletFacets

#print axioms TripletFacets.path_bound
#print axioms TripletFacets.wall_iff
#print axioms TripletFacets.no_wall_iff
