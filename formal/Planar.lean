import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# PC-15824: the planar qubit criterion in real coordinates

Write L = [[a,b],[b,c]] for the matrix recovered from planar data.
For x = 1 - f, the planar block of the real covariance is x I - L,
the normal entry is a+c-x, and the two unspecified correlations are
free. These results solve that exact real positive-completion problem.
The Kraus-to-coordinate reduction and the realization by Pauli mixtures
are given in the paper.
-/

noncomputable section
namespace Planar

def psd2 (a b c : ℝ) : Prop :=
  ∀ u v : ℝ, 0 ≤ a*u^2 + 2*b*u*v + c*v^2

theorem minors (a b c : ℝ) :
    psd2 a b c ↔ 0 ≤ a ∧ 0 ≤ c ∧ b^2 ≤ a*c := by
  constructor
  · intro h
    have ha : 0 ≤ a := by simpa using h 1 0
    have hc : 0 ≤ c := by simpa using h 0 1
    refine ⟨ha,hc,?_⟩
    rcases ha.eq_or_lt with he|hp
    · subst a
      have h1 := h (-(c+1)) b
      nlinarith [mul_nonneg hc (sq_nonneg b)]
    · apply le_of_mul_le_mul_left _ hp
      linarith [h (-b) a]
  · rintro ⟨ha,hc,hd⟩ u v
    rcases ha.eq_or_lt with he|hp
    · subst a
      have hb : b = 0 := sq_eq_zero_iff.mp (by nlinarith [sq_nonneg b])
      subst b
      simpa using mul_nonneg hc (sq_nonneg v)
    · apply le_of_mul_le_mul_left _ hp
      linarith [sq_nonneg (a*u+b*v),mul_le_mul_of_nonneg_right hd (sq_nonneg v)]

def gap (a b c : ℝ) := Real.sqrt ((a-c)^2+4*b^2)
def top (a b c : ℝ) := (a+c+gap a b c)/2

theorem gap_sq (a b c : ℝ) : gap a b c ^ 2 = (a-c)^2+4*b^2 :=
  Real.sq_sqrt (by positivity)

theorem block_iff (a b c x : ℝ) :
    psd2 (x-a) (-b) (x-c) ↔ top a b c ≤ x := by
  rw [minors]
  unfold top
  have hg : 0 ≤ gap a b c := Real.sqrt_nonneg _
  have hs := gap_sq a b c
  constructor
  · rintro ⟨h1,h2,h3⟩
    have h4 : gap a b c ≤ 2*x-a-c := by
      by_contra! hz
      have hu : 0 ≤ 2*x-a-c := by linarith
      have hv := mul_self_lt_mul_self hu hz
      nlinarith
    linarith
  · intro h
    have hm : a-c ≤ gap a b c := by
      by_contra! hz
      nlinarith [mul_self_lt_mul_self hg hz, sq_nonneg b]
    have hn : c-a ≤ gap a b c := by
      by_contra! hz
      nlinarith [mul_self_lt_mul_self hg hz, sq_nonneg b]
    have hu : gap a b c ≤ 2*x-a-c := by linarith
    exact ⟨by linarith, by linarith, by nlinarith [mul_self_le_mul_self hg hu]⟩

/-- Full symmetric 3 by 3 completion. Its diagonal sums to x. -/
def completed (a b c x p q : ℝ) : Prop :=
  ∀ u v w : ℝ, 0 ≤ (x-a)*u^2 + 2*(-b)*u*v + (x-c)*v^2 +
      2*p*u*w + 2*q*v*w + (a+c-x)*w^2

theorem completion (a b c x : ℝ) :
    (∃ p q, completed a b c x p q) ↔ top a b c ≤ x ∧ x ≤ a+c := by
  rw [← block_iff]
  constructor
  · rintro ⟨p,q,h⟩
    refine ⟨fun u v => ?_,?_⟩
    · simpa using h u v 0
    · have hn : 0 ≤ a+c-x := by simpa using h 0 0 1
      linarith
  · rintro ⟨h1,h2⟩
    refine ⟨0,0,?_⟩
    intro u v w
    simpa using add_nonneg (h1 u v) (mul_nonneg (sub_nonneg.mpr h2) (sq_nonneg w))

def attainable (a b c f : ℝ) : Prop :=
  ∃ x : ℝ, 0 ≤ x ∧ x ≤ 1 ∧ f = 1 - x ∧ ∃ p q, completed a b c x p q

theorem interval (a b c f : ℝ) :
    attainable a b c f ↔ max 0 (1-(a+c)) ≤ f ∧ f ≤ 1-top a b c := by
  rw [max_le_iff]
  constructor
  · rintro ⟨x,_,hu,hf,h⟩
    obtain ⟨h1,h2⟩ := (completion a b c x).mp h
    exact ⟨⟨by linarith,by linarith⟩,by linarith⟩
  · rintro ⟨⟨hu,hl⟩,hf⟩
    refine ⟨1-f,?_,by linarith,by ring,(completion a b c (1-f)).mpr ⟨by linarith,by linarith⟩⟩
    unfold top at hf
    have hg : 0 ≤ gap a b c := Real.sqrt_nonneg _
    linarith

theorem determinant (a b c : ℝ) :
    a*c-b^2 = top a b c * (a+c-top a b c) := by
  unfold top
  linarith [gap_sq a b c]

theorem uniqueness {a b c : ℝ} (hc : ∃ f, attainable a b c f) :
    (∀ f g, attainable a b c f → attainable a b c g → f = g) ↔
    a*c-b^2 = 0 ∨ top a b c = 1 := by
  obtain ⟨w,hw⟩ := hc
  obtain ⟨hlo,hhi⟩ := (interval a b c w).mp hw
  have hle := hlo.trans hhi
  obtain ⟨h0,h1⟩ := max_le_iff.mp hle
  have hg : 0 ≤ gap a b c := Real.sqrt_nonneg _
  have h2 : a+c ≤ 2*top a b c := by unfold top; linarith
  have hd := determinant a b c
  constructor
  · intro h
    have he := h (max 0 (1-(a+c))) (1-top a b c)
      ((interval _ _ _ _).mpr ⟨le_rfl,hle⟩) ((interval _ _ _ _).mpr ⟨hle,le_rfl⟩)
    rcases le_total (1-(a+c)) 0 with hl|hr
    · rw [max_eq_left hl] at he
      exact Or.inr (by linarith)
    · rw [max_eq_right hr] at he
      have he' : a+c-top a b c = 0 := by linarith
      rw [he',mul_zero] at hd
      exact Or.inl hd
  · intro h f g hf hg'
    obtain ⟨hfl,hfu⟩ := (interval a b c f).mp hf
    obtain ⟨hgl,hgu⟩ := (interval a b c g).mp hg'
    obtain ⟨hf0,hf1⟩ := max_le_iff.mp hfl
    obtain ⟨hg0,hg1⟩ := max_le_iff.mp hgl
    rcases h with he|he
    · rw [he] at hd
      rcases mul_eq_zero.mp hd.symm with e|e <;> linarith
    · linarith

/-- Three directions e₁, e₂ and (e₁+e₂)/√2 have quadratic losses
a, c and (a+2b+c)/2. These values specify the cross entry b. -/
theorem decode (a b c w : ℝ) :
    (a + 2*b + c)/2 = w ↔ b = w - (a+c)/2 := by
  constructor <;> intro h <;> linarith

/-- The strictly noisy example from the paper. -/
theorem noisy (f : ℝ) :
    attainable (8/25) (-6/25) (9/50) f ↔ f = 1/2 := by
  have h : gap (8/25) (-6/25) (9/50) = 1/2 := by
    have hn : 0 ≤ gap (8/25) (-6/25) (9/50) := Real.sqrt_nonneg _
    have hs : (gap (8/25) (-6/25) (9/50) - 1/2) *
        (gap (8/25) (-6/25) (9/50) + 1/2) = 0 := by
      linarith [gap_sq (8/25) (-6/25) (9/50)]
    rcases mul_eq_zero.mp hs with he|he <;> linarith
  rw [interval, max_le_iff]
  unfold top
  rw [h]
  constructor
  · rintro ⟨⟨_,h1⟩,h2⟩
    linarith
  · intro he
    exact ⟨⟨by linarith, by linarith⟩, by linarith⟩

/-- The same three axes with equal losses need not fix the fidelity. -/
theorem broad (f : ℝ) :
    attainable (1/4) 0 (1/4) f ↔ 1/2 ≤ f ∧ f ≤ 3/4 := by
  have h : gap (1/4) 0 (1/4) = 0 := by
    unfold gap
    simp
  rw [interval,max_le_iff]
  unfold top
  rw [h]
  constructor
  · rintro ⟨⟨_,h1⟩,h2⟩
    exact ⟨by linarith,by linarith⟩
  · rintro ⟨h1,h2⟩
    exact ⟨⟨by linarith,by linarith⟩,by linarith⟩

end Planar

#print axioms Planar.minors
#print axioms Planar.block_iff
#print axioms Planar.completion
#print axioms Planar.interval
#print axioms Planar.uniqueness
#print axioms Planar.noisy
#print axioms Planar.broad
