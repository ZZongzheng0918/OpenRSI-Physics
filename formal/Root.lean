import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith

/-!
# Uniqueness of rooted lifts for triplet geometries

The two directed relations orient the same graph. The hypotheses give directed
paths from a prescribed root to each vertex. In the geometric application the
two circle configurations have already been aligned, so their lifts differ
by integral multiples of the period, taken here to be one.
-/

namespace TripletRoot

variable {V : Type*} {A B : V → V → Prop} {r : V}

/-- Directed walks, including the walk of length zero. -/
inductive Reach (A : V → V → Prop) (r : V) : V → Prop
  | here : Reach A r r
  | step {i j} : Reach A r i → A i j → Reach A r j

def Rooted (A : V → V → Prop) (r : V) : Prop :=
  ∀ v, Reach A r v

def SameGraph (A B : V → V → Prop) : Prop :=
  ∀ i j, (A i j ∨ A j i) ↔ (B i j ∨ B j i)

def Lift (A : V → V → Prop) (x : V → ℝ) : Prop :=
  ∀ i j, A i j → 0 < x j - x i ∧ x j - x i < 1

/-- A potential increasing along one rooted relation and decreasing along
the other is constant. Neither acyclicity nor finiteness is needed here. -/
theorem constant_of_rooted {p : V → ℝ}
    (ha : Rooted A r) (hb : Rooted B r)
    (up : ∀ i j, A i j → p i ≤ p j)
    (down : ∀ i j, B i j → p j ≤ p i) (v : V) : p v = p r := by
  have ha' : p r ≤ p v := by
    induction ha v with
    | here => exact le_rfl
    | step _ e ih => exact le_trans ih (up _ _ e)
  have hb' : p v ≤ p r := by
    clear ha'
    induction hb v with
    | here => exact le_rfl
    | step _ e ih => exact le_trans (down _ _ e) ih
  exact le_antisymm hb' ha'

/-- The integral displacement from x to y cannot increase on an x-arrow. -/
theorem displacement {x y : V → ℝ} {d : V → ℤ}
    (g : SameGraph A B) (hx : Lift A x) (hy : Lift B y)
    (hd : ∀ v, y v - x v = (d v : ℝ)) {i j : V} (e : A i j) :
    (d j : ℝ) ≤ (d i : ℝ) := by
  have lt : y j - y i < 1 := by
    rcases (g i j).mp (.inl e) with h | h
    · exact (hy i j h).2
    · linarith [(hy j i h).1]
  have hgap : d j ≤ d i := by
    by_contra! h
    have h1 : d i + 1 ≤ d j := by omega
    have h2 : (d i : ℝ) + 1 ≤ (d j : ℝ) := by exact_mod_cast h1
    linarith [(hx i j e).1, hd i, hd j]
  exact_mod_cast hgap

/-- Uniqueness, including all lifts, all integer shifts and all arrows. -/
theorem integer_lifts {x y : V → ℝ} {d : V → ℤ}
    (ha : Rooted A r) (hb : Rooted B r) (g : SameGraph A B)
    (hx : Lift A x) (hy : Lift B y)
    (hroot : x r = y r) (hd : ∀ v, y v - x v = (d v : ℝ)) :
    x = y ∧ (∀ v, d v = 0) ∧ A = B := by
  have hbdec : ∀ i j, B i j → (d i : ℝ) ≤ (d j : ℝ) := by
    intro i j e
    have rev : SameGraph B A := fun u v => (g u v).symm
    have neg : ∀ v, x v - y v = ((-d v : ℤ) : ℝ) := by
      intro v
      rw [Int.cast_neg, ← hd]
      linarith
    have h := displacement (d := fun v => -d v) rev hy hx neg e
    simp only [Int.cast_neg, neg_le_neg_iff] at h
    exact h
  have hzero (v : V) : (d v : ℝ) = 0 := by
    have h := constant_of_rooted (p := fun u => (d u : ℝ)) hb ha hbdec
      (fun _ _ e => displacement g hx hy hd e) v
    change (d v : ℝ) = (d r : ℝ) at h
    rw [h, ← hd, hroot, sub_self]
  have hxy : x = y := by
    funext v
    linarith [hd v, hzero v]
  refine ⟨hxy, fun v => ?_, ?_⟩
  · exact_mod_cast hzero v
  · subst y
    funext i j
    apply propext
    constructor
    · intro e
      rcases (g i j).mp (.inl e) with h | h
      · exact h
      · linarith [(hx i j e).1, (hy j i h).1]
    · intro e
      rcases (g i j).mpr (.inl e) with h | h
      · exact h
      · linarith [(hy i j e).1, (hx j i h).1]

/-- The final gradient argument in the small-cycle-space corollary.
Here p integrates the difference of the two signed arrow functions.
An edge pointing the same way contributes zero, and a disagreement
contributes plus or minus two. -/
theorem gradient_unique {p : V → ℝ}
    (ha : Rooted A r) (hb : Rooted B r)
    (fa : ∀ i j, A i j → (B i j ∧ p j - p i = 0) ∨ p j - p i = 2)
    (fb : ∀ i j, B i j → (A i j ∧ p j - p i = 0) ∨ p j - p i = -2) :
    A = B := by
  have up : ∀ i j, A i j → p i ≤ p j := by
    intro i j h
    rcases fa i j h with ⟨_, h0⟩ | h2 <;> linarith
  have down : ∀ i j, B i j → p j ≤ p i := by
    intro i j h
    rcases fb i j h with ⟨_, h0⟩ | h2 <;> linarith
  have eq := constant_of_rooted ha hb up down
  funext i j
  apply propext
  constructor
  · intro e
    rcases fa i j e with h | h
    · exact h.1
    · linarith [eq i, eq j]
  · intro e
    rcases fb i j e with h | h
    · exact h.1
    · linarith [eq i, eq j]

end TripletRoot

#print axioms TripletRoot.constant_of_rooted
#print axioms TripletRoot.displacement
#print axioms TripletRoot.integer_lifts
#print axioms TripletRoot.gradient_unique
