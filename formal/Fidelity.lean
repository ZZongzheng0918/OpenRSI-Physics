import Mathlib.Topology.Order.Compact
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Topology.Algebra.Ring.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
# A regularized sign test for process fidelity (PC-15824)

The proof separates the assertion about real parameters from any
particular way of testing polynomial signs. The outer variable t is a
strict threshold for a squared fidelity gap. The inner variable s is the
penalty parameter. The bounds for s may depend on t, but are uniform over
all candidate factors. The last theorem treats real coordinates of paired Choi factors with
any finite list of quadratic measurement equations. Compactness and
the growth estimate are proved from the marginal constraints. The
complex-to-real coefficient substitution and the evaluation of the
sign test by polynomial algebra are described in the accompanying work.

All scalars are exact reals. There is no rank assumption.
-/

namespace Fidelity
noncomputable section

variable {X : Type*} [TopologicalSpace X]

/-- Compact separation of a positive discrepancy from the common zero set. -/
theorem separation (P q : X → ℝ) (hp : Continuous P) (hq : Continuous q)
    (hn : ∀ x, 0 ≤ P x)
    (hc : IsCompact {x | P x ≤ 1})
    (hz : ∀ x, P x = 0 → q x = 0) {t : ℝ} (ht : 0 < t) :
    ∃ c : ℝ, 0 < c ∧ ∀ x, t ≤ q x → c ≤ P x := by
  let S := {x | P x ≤ 1} ∩ {x | t ≤ q x}
  have cs : IsCompact S := hc.inter_right (isClosed_le continuous_const hq)
  by_cases h : S.Nonempty
  · obtain ⟨y, hy, hmin⟩ := cs.exists_isMinOn h hp.continuousOn
    have hy1 : P y ≤ 1 := hy.1
    have hy2 : t ≤ q y := hy.2
    have hy' : 0 < P y := by
      by_contra! ha
      have hq0 := hz y (le_antisymm ha (hn y))
      linarith
    refine ⟨P y, hy', ?_⟩
    intro x hx
    by_cases hs : P x ≤ 1
    · exact hmin (show x ∈ S from ⟨hs,hx⟩)
    · exact hy1.trans (le_of_not_ge hs)
  · refine ⟨1, one_pos, ?_⟩
    intro x hx
    by_contra! hs
    exact h ⟨x,hs.le,hx⟩

/-- A nonnegative sextic in the application. Nonnegativity alone suffices
for this real-parameter reduction. -/
def test (P q R : X → ℝ) (t s : ℝ) (x : X) :=
  P x + s * (t - q x) + s^2 * R x

/-- The order of the two small positive parameters is explicit. -/
def lexNonneg (P q R : X → ℝ) : Prop :=
  ∃ T : ℝ, 0 < T ∧ ∀ t : ℝ, 0 < t → t < T →
    ∃ δ : ℝ, 0 < δ ∧ ∀ s : ℝ, 0 < s → s < δ →
      ∀ x, 0 ≤ test P q R t s x

/-- Vanishing of the discrepancy on the exact fiber is equivalent to
the nested nonnegativity test on the entire, possibly unbounded space. -/
theorem zero_iff_sign (P q R : X → ℝ) (hp : Continuous P) (hq : Continuous q)
    (hn : ∀ x, 0 ≤ P x) (hnq : ∀ x, 0 ≤ q x) (hr : ∀ x, 0 ≤ R x)
    (hc : IsCompact {x | P x ≤ 1})
    {C : ℝ} (hC : 0 < C) (hg : ∀ x, q x ≤ C * (1 + P x)) :
    (∀ x, P x = 0 → q x = 0) ↔ lexNonneg P q R := by
  constructor
  · intro hz
    refine ⟨1, one_pos, ?_⟩
    intro t ht _
    obtain ⟨c, hcp, hcl⟩ := separation P q hp hq hn hc hz ht
    have hden : 0 < C * (1 + c) := by positivity
    refine ⟨c / (C * (1 + c)), div_pos hcp hden, ?_⟩
    intro s hs hu x
    have hR := mul_nonneg (sq_nonneg s) (hr x)
    unfold test
    by_cases hlo : q x ≤ t
    · exact add_nonneg (add_nonneg (hn x) (mul_nonneg hs.le (sub_nonneg.mpr hlo))) hR
    have hl := hcl x (le_of_not_ge hlo)
    have hsC := (lt_div_iff₀ hden).mp hu
    have hsmall : 0 < 1 - s * C := by
      by_contra! h
      have h1 : 1 ≤ s * C := by linarith
      have h2 := mul_le_mul_of_nonneg_right h1 hcp.le
      linarith
    have hstep := mul_nonneg hsmall.le (sub_nonneg.mpr hl)
    have hprod := mul_le_mul_of_nonneg_left (hg x) hs.le
    linarith [mul_pos hs ht]
  · rintro ⟨T, hT, hpos⟩ x hx
    by_contra he
    have hq' : 0 < q x := lt_of_le_of_ne (hnq x) (Ne.symm he)
    obtain ⟨t, ht, ht'⟩ := exists_between (lt_min hT hq')
    obtain ⟨δ, hd, hd'⟩ := hpos t ht (lt_min_iff.mp ht').1
    have hg' : 0 < q x - t := sub_pos.mpr (lt_min_iff.mp ht').2
    have hR : 0 < R x + 1 := by linarith [hr x]
    obtain ⟨s, hs, hs'⟩ := exists_between (lt_min hd (div_pos hg' hR))
    have hspec := hd' s hs (lt_min_iff.mp hs').1 x
    have htop := (lt_div_iff₀ hR).mp (lt_min_iff.mp hs').2
    have hbad := mul_lt_mul_of_pos_left htop hs
    unfold test at hspec
    linarith [sq_nonneg s]

/-- A candidate's trace and the target fidelity need not be normalized
off the exact fiber. Here E is the total squared error, T is the trace
and F is the overlap with the normalized maximally entangled vector.
The constant B permits the trace error to be controlled by a sum of
squares of marginal errors instead of being a separate equation. -/
theorem paired_iff (E T F U : X → ℝ) (hE : Continuous E) (hF : Continuous F)
    (hn : ∀ x, 0 ≤ E x) (hf : ∀ x, 0 ≤ F x) (hb : ∀ x, F x ≤ T x)
    (hu : ∀ x, 0 ≤ U x) (hc : ∀ a : ℝ, IsCompact {x | T x ≤ a})
    {B : ℝ} (hB : 0 < B) (htrace : ∀ x, (T x - 1)^2 ≤ B * E x) :
    (∀ x y, E x = 0 → E y = 0 → F x = F y) ↔
      lexNonneg (fun z : X × X => E z.1 + E z.2)
        (fun z => (F z.1 - F z.2)^2) (fun z => U z.1 + U z.2) := by
  let P := fun z : X × X => E z.1 + E z.2
  let q := fun z : X × X => (F z.1 - F z.2)^2
  have hp : Continuous P := (hE.comp continuous_fst).add (hE.comp continuous_snd)
  have hq : Continuous q := ((hF.comp continuous_fst).sub (hF.comp continuous_snd)).pow 2
  have small (x) (hx : E x ≤ 1) : T x ≤ B + 2 := by
    nlinarith [mul_le_mul_of_nonneg_left hx hB.le, htrace x, sq_nonneg (T x - 2)]
  have hk : IsCompact {z | P z ≤ 1} := by
    apply ((hc (B + 2)).prod (hc (B + 2))).of_isClosed_subset (isClosed_le hp continuous_const)
    rintro ⟨x,y⟩ h
    change E x + E y ≤ 1 at h
    exact ⟨small x (by linarith [hn y]), small y (by linarith [hn x])⟩
  have hp0 : ∀ z, 0 ≤ P z := fun z => add_nonneg (hn z.1) (hn z.2)
  have hf2 (x) : F x ^ 2 ≤ 2 + 2 * B * E x := by
    have h1 := mul_self_le_mul_self (hf x) (hb x)
    nlinarith [htrace x, sq_nonneg (T x - 2)]
  have hg (z) : q z ≤ (8 + 4 * B) * (1 + P z) := by
    dsimp [q,P]
    nlinarith [hf2 z.1, hf2 z.2, sq_nonneg (F z.1 + F z.2), hn z.1, hn z.2]
  refine Iff.trans ?_ (zero_iff_sign P q (fun z => U z.1 + U z.2)
    hp hq hp0 (fun z => sq_nonneg _) (fun z => add_nonneg (hu _) (hu _))
    hk (show 0 < 8 + 4 * B by positivity) hg)
  constructor
  · rintro h ⟨x,y⟩ hz
    change E x + E y = 0 at hz
    have he := h x y (by linarith [hn x, hn y]) (by linarith [hn x, hn y])
    change (F x - F y)^2 = 0
    rw [he, sub_self, zero_pow (by decide : 2 ≠ 0)]
  · intro h x y hx hy
    exact sub_eq_zero.mp (sq_eq_zero_iff.mp (h (x,y) (by simp [P,hx,hy])))

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- Squared Frobenius norm after listing real and imaginary parts. -/
def mass (x : ι → ℝ) : ℝ := ∑ i, (x i)^2

/-- The sum of coordinate sixth powers is used only as a regularizer. -/
def sixth (x : ι → ℝ) : ℝ := ∑ i, (x i)^6

/-- A finite list of scalar residuals, including real and imaginary
parts of matrix equations, is used without a linear-independence condition. -/
def loss (r : κ → (ι → ℝ) → ℝ) (x : ι → ℝ) : ℝ := ∑ i, (r i x)^2

theorem mass_compact (a : ℝ) : IsCompact {x : ι → ℝ | mass x ≤ a} := by
  have hmass : Continuous (mass (ι := ι)) :=
    continuous_finsetSum _ (fun i _ => (continuous_apply i).pow 2)
  have hbox : IsCompact {x : ι → ℝ | ∀ i, x i ∈ Set.Icc (-(a+1)) (a+1)} :=
    isCompact_pi_infinite (fun _ => isCompact_Icc)
  apply hbox.of_isClosed_subset (isClosed_le hmass continuous_const)
  intro x hx i
  have hle : (x i)^2 ≤ mass x :=
    Finset.single_le_sum (f := fun k => (x k)^2) (fun k _ => sq_nonneg _) (Finset.mem_univ i)
  change mass x ≤ a at hx
  constructor
  · nlinarith [sq_nonneg (x i + 1)]
  · nlinarith [sq_nonneg (x i - 1)]

omit [Fintype ι] in
theorem loss_zero (r : κ → (ι → ℝ) → ℝ) (x) :
    loss r x = 0 ↔ ∀ i, r i x = 0 := by
  unfold loss
  rw [Finset.sum_eq_zero_iff_of_nonneg (fun i _ => sq_nonneg _)]
  simp only [Finset.mem_univ, forall_const, sq_eq_zero_iff]

/-- Finite Cauchy-Schwarz with the constant vector. -/
theorem sum_bound (f : ι → ℝ) :
    (∑ i, f i)^2 ≤ (Fintype.card ι : ℝ) * ∑ i, (f i)^2 := by
  simpa using Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun _ => (1 : ℝ)) f

/-! Real coordinates of a Choi factor.

D labels input and output basis states. W lists column and real/imaginary
component jointly. If B is a complex Choi factor, use columns a of B and
take W to consist of pairs (a, component). Thus x(i,j,w) is the indicated
real coordinate of B[(i,j),a]. Other constraints may include arbitrary
continuous observed-data residuals as well as both components of all
off-diagonal input marginal errors.
-/

abbrev Factor (D W : Type*) := D × D × W → ℝ

variable {D W : Type*} [Fintype D] [Nonempty D] [Fintype W]

/-- Overlap of BB† with the normalized maximally entangled projector. -/
def overlap (x : Factor D W) : ℝ :=
  (∑ w, (∑ i, x (i,i,w))^2) / (Fintype.card D : ℝ)

/-- Error in a diagonal input marginal. -/
def diag (i : D) (x : Factor D W) : ℝ :=
  (∑ j, ∑ w, (x (i,j,w))^2) - (Fintype.card D : ℝ)⁻¹

theorem overlap_bounds (x : Factor D W) : 0 ≤ overlap x ∧ overlap x ≤ mass x := by
  classical
  have hd : (0 : ℝ) < Fintype.card D := by exact_mod_cast Fintype.card_pos
  unfold overlap
  refine ⟨div_nonneg (Finset.sum_nonneg fun i _ => sq_nonneg _) hd.le,
    (div_le_iff₀ hd).mpr ?_⟩
  have hdiag : (∑ w, ∑ i, (x (i,i,w))^2) ≤ mass x := by
    unfold mass
    rw [Finset.sum_comm, Fintype.sum_prod_type]
    apply Finset.sum_le_sum
    intro i _
    rw [Fintype.sum_prod_type]
    exact Finset.single_le_sum (f := fun j => ∑ w, (x (i,j,w))^2)
      (fun _ _ => Finset.sum_nonneg (fun _ _ => sq_nonneg _)) (Finset.mem_univ i)
  calc
    _ ≤ ∑ w, (Fintype.card D : ℝ) * ∑ i, (x (i,i,w))^2 :=
      Finset.sum_le_sum (fun w _ => sum_bound (fun i => x (i,i,w)))
    _ ≤ mass x * (Fintype.card D : ℝ) := by
      rw [← Finset.mul_sum, mul_comm (mass x)]
      exact mul_le_mul_of_nonneg_left hdiag hd.le

theorem marginal_control (x : Factor D W) :
    (mass x - 1)^2 ≤ (Fintype.card D : ℝ) * loss diag x := by
  have hd : (0 : ℝ) < Fintype.card D := by exact_mod_cast Fintype.card_pos
  have hs : (∑ i, diag i x) = mass x - 1 := by
    unfold diag mass
    rw [Finset.sum_sub_distrib, Fintype.sum_prod_type]
    simp only [Fintype.sum_prod_type, Finset.sum_const, Finset.card_univ, nsmul_eq_mul,
      mul_inv_cancel₀ hd.ne']
  rw [← hs]
  exact sum_bound (fun i => diag i x)

omit [Fintype ι] in
theorem continuous_loss (r : κ → (ι → ℝ) → ℝ) (hr : ∀ i, Continuous (r i)) :
    Continuous (loss r) := continuous_finsetSum _ (fun i _ => (hr i).pow 2)

omit [Nonempty D] in
theorem continuous_overlap : Continuous (overlap (D := D) (W := W)) := by
  unfold overlap
  apply Continuous.div_const
  exact continuous_finsetSum _ (fun w _ =>
    (continuous_finsetSum _ (fun i _ => continuous_apply (i,i,w))).pow 2)

omit [Nonempty D] in
theorem continuous_diag (i : D) : Continuous (diag (W := W) i) := by
  unfold diag
  refine Continuous.sub ?_ continuous_const
  exact continuous_finsetSum _ (fun j _ =>
    continuous_finsetSum _ (fun w _ => (continuous_apply (i,j,w)).pow 2))

/-- Total squared penalty at one Choi factor. -/
def penalty (r : κ → Factor D W → ℝ) (x : Factor D W) : ℝ := loss diag x + loss r x

/-- Input marginal diagonal constraints and the other exact equations. -/
def feasible (r : κ → Factor D W → ℝ) (x : Factor D W) : Prop :=
  (∀ i, diag i x = 0) ∧ (∀ j, r j x = 0)

omit [Nonempty D] in
theorem penalty_zero (r : κ → Factor D W → ℝ) (x) :
    penalty r x = 0 ↔ feasible r x := by
  have h1 : 0 ≤ loss diag x := Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  have h2 : 0 ≤ loss r x := Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  unfold penalty feasible
  rw [← loss_zero diag x, ← loss_zero r x]
  constructor
  · intro h
    exact ⟨by linarith, by linarith⟩
  · rintro ⟨ha,hb⟩
    rw [ha,hb,add_zero]

/-- Exact uniqueness, including singular and rank-changing data, is
equivalent to a sign condition without any residual equations on the
right-hand side. The input data enter only in the continuous residuals.
For quadratic residuals the test is a sextic on two real coordinate arrays. -/
theorem fidelity_iff (r : κ → Factor D W → ℝ) (hr : ∀ i, Continuous (r i)) :
    (∀ x y, feasible r x → feasible r y → overlap x = overlap y) ↔
      lexNonneg (fun z : Factor D W × Factor D W => penalty r z.1 + penalty r z.2)
        (fun z => (overlap z.1 - overlap z.2)^2)
        (fun z => sixth z.1 + sixth z.2) := by
  have hd : (0 : ℝ) < Fintype.card D := by exact_mod_cast Fintype.card_pos
  have he : Continuous (penalty r) :=
    (continuous_loss _ continuous_diag).add (continuous_loss _ hr)
  have hn (x) : 0 ≤ penalty r x := add_nonneg
    (Finset.sum_nonneg (fun _ _ => sq_nonneg _))
    (Finset.sum_nonneg (fun _ _ => sq_nonneg _))
  have hu (x : Factor D W) : 0 ≤ sixth x := by
    apply Finset.sum_nonneg
    intro i _
    positivity
  have htrace (x) : (mass x - 1)^2 ≤ (Fintype.card D : ℝ) * penalty r x := by
    apply (marginal_control x).trans
    exact mul_le_mul_of_nonneg_left (le_add_of_nonneg_right
      (Finset.sum_nonneg (fun _ _ => sq_nonneg _))) hd.le
  have h := paired_iff (penalty r) mass overlap sixth he continuous_overlap hn
    (fun x => (overlap_bounds x).1) (fun x => (overlap_bounds x).2)
    hu mass_compact hd htrace
  simpa only [penalty_zero] using h

/-- Each real scalar equality is a homogeneous quadratic form evaluated
against a prescribed scalar. C need not be symmetric. Linear combinations
of the measurement matrices cover exact averages. -/
def equation (C : κ → ι → ι → ℝ) (b : κ → ℝ) (k : κ) (x : ι → ℝ) : ℝ :=
  (∑ i, ∑ j, C k i j * x i * x j) - b k

omit [Fintype κ] in
theorem continuous_equation (C : κ → ι → ι → ℝ) (b : κ → ℝ) (k : κ) :
    Continuous (equation C b k) := by
  unfold equation
  refine Continuous.sub ?_ continuous_const
  exact continuous_finsetSum _ (fun i _ => continuous_finsetSum _ (fun j _ =>
    ((continuous_const (y := C k i j)).mul (continuous_apply i)).mul (continuous_apply j)))

/-! To specify a ray row, contract each factor column with
ψ_i * conj(ψ_j) and take the real and imaginary parts as two real
linear forms. A weight d multiplies both squares (normalized Choi
convention). For a weighted average, concatenate the lists of real
forms and multiply each weight by the corresponding averaging weight.
The identity below verifies this passage from sums of weighted
squared amplitudes to the coefficient matrix used by equation. -/

variable {L : Type*} [Fintype L]

def gram (w : L → ℝ) (a : L → ι → ℝ) (i j : ι) : ℝ :=
  ∑ l, w l * a l i * a l j

theorem gram_identity (w : L → ℝ) (a : L → ι → ℝ) (x : ι → ℝ) :
    (∑ i, ∑ j, gram w a i j * x i * x j) =
      ∑ l, w l * (∑ i, a l i * x i)^2 := by
  unfold gram
  simp only [Finset.sum_mul]
  calc
    _ = ∑ i, ∑ l, ∑ j, w l * a l i * a l j * x i * x j :=
      Finset.sum_congr rfl (fun _ _ => Finset.sum_comm)
    _ = ∑ l, ∑ i, ∑ j, w l * a l i * a l j * x i * x j := Finset.sum_comm
    _ = _ := by
      apply Finset.sum_congr rfl
      intro l _
      simp only [sq, Finset.sum_mul, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro i _
      apply Finset.sum_congr rfl
      intro j _
      ring

/-- Coefficient-only version. The rows include real and imaginary
off-diagonal marginal errors (right-hand side zero), together with
individual probe and averaged-probe equations. No regularity or rank
hypothesis on the coefficients is imposed. -/
theorem quadratic_fidelity_iff
    (C : κ → D × D × W → D × D × W → ℝ) (b : κ → ℝ) :
    (∀ x y, feasible (equation C b) x → feasible (equation C b) y →
      overlap x = overlap y) ↔
      lexNonneg (fun z : Factor D W × Factor D W =>
        penalty (equation C b) z.1 + penalty (equation C b) z.2)
        (fun z => (overlap z.1 - overlap z.2)^2)
        (fun z => sixth z.1 + sixth z.2) :=
  fidelity_iff _ (continuous_equation C b)

end
end Fidelity

#print axioms Fidelity.zero_iff_sign
#print axioms Fidelity.paired_iff
#print axioms Fidelity.overlap_bounds
#print axioms Fidelity.marginal_control
#print axioms Fidelity.fidelity_iff

#print axioms Fidelity.quadratic_fidelity_iff
#print axioms Fidelity.gram_identity
