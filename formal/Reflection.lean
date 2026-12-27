import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Local reflection and reconstruction in a real inner product space

The vectors are oriented propagation directions. For a ray with base point
`q`, direction `u` and parameter `t`, its impact point is `q + t • u`.
The final two impacts are `X` and `Z = p + s • w`. Write `D = p - X`
and `B = F - t`, where `F = t + ‖Z - X‖ - s`.

These results check the pointwise and first-variation calculations.
Existence of smooth mirror patches and global path selection are separate issues.
-/

open scoped RealInnerProductSpace Topology

namespace Reflection

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {u v w D : E} {B s : ℝ}

section ReflectionLaw

theorem normal_sq (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) :
    ‖u - v‖ ^ 2 = 2 * (1 - ⟪u, v⟫) := by
  rw [norm_sub_sq_real, hu, hv]
  ring

theorem incidence_pos (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (hne : u ≠ v) :
    0 < 1 - ⟪u, v⟫ := by
  have h := sq_pos_of_pos (norm_pos_iff.mpr (sub_ne_zero.mpr hne))
  rw [normal_sq hu hv] at h
  exact (mul_pos_iff_of_pos_left two_pos).mp h

theorem incident_component (hu : ‖u‖ = 1) (v : E) :
    ⟪u - v, u⟫ = 1 - ⟪u, v⟫ := by
  rw [inner_sub_left, real_inner_self_eq_norm_sq, hu, one_pow, real_inner_comm u v]

theorem outgoing_component (hv : ‖v‖ = 1) (u : E) :
    ⟪u - v, v⟫ = -(1 - ⟪u, v⟫) := by
  rw [inner_sub_left, real_inner_self_eq_norm_sq, hv, one_pow, neg_sub]

/-- Reflecting the incoming direction in the plane normal to `u - v` gives `v`. -/
theorem specular (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (hne : u ≠ v) :
    u - (2 * ⟪u - v, u⟫ / ‖u - v‖ ^ 2) • (u - v) = v := by
  have h := mul_pos two_pos (incidence_pos hu hv hne)
  rw [normal_sq hu hv, incident_component hu, div_self h.ne', one_smul, sub_sub_cancel]

/-- For a velocity `z + dt • u`, tangency determines the scalar `dt`. -/
theorem pfaff_iff (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (hne : u ≠ v) (z : E) (dt : ℝ) :
    ⟪u - v, z + dt • u⟫ = 0 ↔ dt = -⟪u - v, z⟫ / (1 - ⟪u, v⟫) := by
  rw [inner_add_right, real_inner_smul_right, incident_component hu,
    eq_div_iff (incidence_pos hu hv hne).ne']
  constructor <;> intro h <;> linarith only [h]

/-- For one bounce, a prescribed signed length and the common impact point
determine both parameters, including at normal incidence. -/
theorem one_bounce_parameters {q p : E} {t F : ℝ}
    (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (hne : u ≠ v)
    (hpt : q + t • u = p + s • v) (hF : F = t - s) :
    t = (⟪u - v, p - q⟫ / (1 - ⟪u, v⟫) + F) / 2 ∧
    s = (⟪u - v, p - q⟫ / (1 - ⟪u, v⟫) - F) / 2 := by
  have h := congrArg (fun y => ⟪u - v, y⟫) hpt
  simp only [inner_add_right, real_inner_smul_right, incident_component hu,
    outgoing_component hv] at h
  have hsum : ⟪u - v, p - q⟫ / (1 - ⟪u, v⟫) = t + s := by
    rw [div_eq_iff (incidence_pos hu hv hne).ne', inner_sub_right]
    linarith only [h]
  rw [hsum, hF]
  constructor <;> ring

end ReflectionLaw

section LastLeg

/-- The quadratic numerator is constant when the offset `e` changes
by a multiple of the difference of the two outer directions. -/
theorem quadratic_invariant (hu : ‖u‖ = 1) (hw : ‖w‖ = 1) (e : E) (t : ℝ) :
    let a := 1 - ⟪u, w⟫
    let n := e - t • (u - w)
    a * ‖e‖ ^ 2 + 2 * ⟪w, e⟫ * ⟪u, e⟫ = a * ‖n‖ ^ 2 + 2 * ⟪w, n⟫ * ⟪u, n⟫ := by
  dsimp only
  have hu' : ⟪u, u - w⟫ = 1 - ⟪u, w⟫ := by
    rw [real_inner_comm (u - w) u, incident_component hu]
  have hw' : ⟪w, u - w⟫ = -(1 - ⟪u, w⟫) := by
    rw [real_inner_comm (u - w) w, outgoing_component hw]
  have he : ⟪e, u - w⟫ = ⟪u, e⟫ - ⟪w, e⟫ := by
    rw [real_inner_comm (u - w) e, inner_sub_left]
  rw [norm_sub_sq_real, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs,
    normal_sq hu hw, real_inner_smul_right, he, inner_sub_right,
    real_inner_smul_right, hw', inner_sub_right, real_inner_smul_right, hu']
  ring

private theorem scaled_unit_sq (hw : ‖w‖ = 1) (r : ℝ) :
    ‖r • w‖ ^ 2 = r ^ 2 := by
  rw [norm_smul, hw, mul_one, Real.norm_eq_abs, sq_abs]

/-- The gap is the last incidence factor times the length of the last leg. -/
theorem gap_factor (hw : ‖w‖ = 1) (h : (B + s) • v = D + s • w) :
    B - ⟪D, w⟫ = (B + s) * (1 - ⟪v, w⟫) := by
  have h' := congrArg (fun y => ⟪y, w⟫) h
  simp only [real_inner_smul_left, inner_add_left, real_inner_self_eq_norm_sq, hw] at h'
  linarith only [h']

private theorem chord_sq_iff (hw : ‖w‖ = 1) (D : E) (B s : ℝ) :
    ‖D + s • w‖ ^ 2 = (B + s) ^ 2 ↔
      s * (2 * (B - ⟪D, w⟫)) = ‖D‖ ^ 2 - B ^ 2 := by
  rw [norm_add_sq_real, real_inner_smul_right, scaled_unit_sq hw]
  constructor <;> intro h <;> linarith only [h]

/-- A positive gap makes the solution of the squared equation a forward leg. -/
theorem leg_pos (hw : ‖w‖ = 1) (hg : 0 < B - ⟪D, w⟫)
    (hs : s = (‖D‖ ^ 2 - B ^ 2) / (2 * (B - ⟪D, w⟫))) : 0 < B + s := by
  have hp := mul_pos two_pos hg
  have hlin := (eq_div_iff hp.ne').mp hs
  have hne : D ≠ B • w := by
    intro he
    rw [he, real_inner_smul_left, real_inner_self_eq_norm_sq, hw, one_pow, mul_one,
      sub_self] at hg
    exact lt_irrefl _ hg
  have hid : (2 * (B - ⟪D, w⟫)) * (B + s) = ‖D - B • w‖ ^ 2 := by
    rw [norm_sub_sq_real, real_inner_smul_right, scaled_unit_sq hw]
    linarith only [hlin]
  apply (mul_pos_iff_of_pos_left hp).mp
  rw [hid]
  exact sq_pos_of_pos (norm_pos_iff.mpr (sub_ne_zero.mpr hne))

/-- Exact reconstruction, with both unknowns explicit. The right side
already enforces positive length and rules out a grazing final bounce. -/
theorem two_bounce_iff (hw : ‖w‖ = 1) (D v : E) (B s : ℝ) :
    (0 < B + s ∧ ‖v‖ = 1 ∧ v ≠ w ∧ (B + s) • v = D + s • w) ↔
    (0 < B - ⟪D, w⟫ ∧ s = (‖D‖ ^ 2 - B ^ 2) / (2 * (B - ⟪D, w⟫)) ∧
      v = (B + s)⁻¹ • (D + s • w)) := by
  constructor
  · rintro ⟨hl, hv, hn, hch⟩
    have hg : 0 < B - ⟪D, w⟫ := by
      rw [gap_factor hw hch]
      exact mul_pos hl (incidence_pos hv hw hn)
    refine ⟨hg, ?_, ?_⟩
    · rw [eq_div_iff (mul_pos two_pos hg).ne', ← chord_sq_iff hw, ← hch, scaled_unit_sq hv]
    · rw [← hch, inv_smul_smul₀ hl.ne']
  · rintro ⟨hg, hs, he⟩
    have hl := leg_pos hw hg hs
    have hch : (B + s) • v = D + s • w := by
      rw [he, smul_inv_smul₀ hl.ne']
    refine ⟨hl, ?_, ?_, hch⟩
    · have hsq := (chord_sq_iff hw D B s).mpr ((eq_div_iff (mul_pos two_pos hg).ne').mp hs)
      have heq := (sq_eq_sq₀ (norm_nonneg _) hl.le).mp hsq
      rw [← hch, norm_smul, Real.norm_eq_abs, abs_of_pos hl] at heq
      exact mul_left_cancel₀ hl.ne' (heq.trans (mul_one _).symm)
    · intro heq
      rw [gap_factor hw hch, heq, real_inner_self_eq_norm_sq, hw, one_pow, sub_self,
        mul_zero] at hg
      exact lt_irrefl _ hg

end LastLeg

section FirstVariation

/-- The signed length variation splits into two normal components and
the difference of the endpoint one-forms. -/
theorem first_variation {dX dZ : E} {dt ds dl dF li lo : ℝ}
    (hl : dl = ⟪v, dZ - dX⟫) (hF : dF = dt + dl - ds)
    (hi : ⟪u, dX⟫ = dt + li) (ho : ⟪w, dZ⟫ = ds + lo) :
    dF = ⟪u - v, dX⟫ + ⟪v - w, dZ⟫ + lo - li := by
  rw [hF, hl, inner_sub_right, inner_sub_left, inner_sub_left, hi, ho]
  ring

theorem last_tangency_iff {dX dZ : E} {dt ds dl dF li lo : ℝ}
    (hl : dl = ⟪v, dZ - dX⟫) (hF : dF = dt + dl - ds)
    (hi : ⟪u, dX⟫ = dt + li) (ho : ⟪w, dZ⟫ = ds + lo)
    (hx : ⟪u - v, dX⟫ = 0) :
    ⟪v - w, dZ⟫ = 0 ↔ dF = lo - li := by
  rw [first_variation hl hF hi ho, hx, zero_add]
  constructor <;> intro h <;> linarith only [h]

end FirstVariation

section Curves

variable {x dt ds : ℝ} {q p U W X Z : ℝ → E} {t r : ℝ → ℝ}
variable {dq dp dU dW dX dZ : E}

/-- Differentiate the impact point along any curve of unit directions.
The ray and unit equations need only hold in a neighborhood of `x`. -/
theorem ray_component (hq : HasDerivAt q dq x) (hU : HasDerivAt U dU x)
    (ht : HasDerivAt t dt x) (hX : HasDerivAt X dX x)
    (hu : ∀ᶠ y in 𝓝 x, ‖U y‖ = 1) (he : ∀ᶠ y in 𝓝 x, X y = q y + t y • U y) :
    ⟪U x, dX⟫ = dt + ⟪U x, dq⟫ := by
  have hconst : HasDerivAt (fun y => ‖U y‖ ^ 2) 0 x := by
    apply (hasDerivAt_const x (1 : ℝ)).congr_of_eventuallyEq
    exact hu.mono fun y hy => by simp [hy]
  have hperp : ⟪U x, dU⟫ = 0 := by linarith only [hU.norm_sq.unique hconst]
  have hDX : HasDerivAt X (dq + (t x • dU + dt • U x)) x :=
    (hq.add (ht.smul hU)).congr_of_eventuallyEq he
  rw [hX.unique hDX, inner_add_right, inner_add_right, real_inner_smul_right,
    real_inner_smul_right, hperp, real_inner_self_eq_norm_sq, hu.self_of_nhds]
  ring

/-- The derivative of the positive chord length in its normalized direction. -/
theorem chord_hasDerivAt (hX : HasDerivAt X dX x) (hZ : HasDerivAt Z dZ x)
    (hne : Z x ≠ X x) (hv : v = ‖Z x - X x‖⁻¹ • (Z x - X x)) :
    HasDerivAt (fun y => ‖Z y - X y‖) ⟪v, dZ - dX⟫ x := by
  have hD : HasDerivAt (fun y => Z y - X y) (dZ - dX) x := hZ.sub hX
  have hn := sub_ne_zero.mpr hne
  have hl : HasDerivAt (fun y => ‖Z y - X y‖) (deriv (fun y => ‖Z y - X y‖) x) x :=
    (hD.differentiableAt.norm ℝ hn).hasDerivAt
  have hsq := (hl.mul hl).unique (by simpa only [pow_two] using! hD.norm_sq)
  have hd : deriv (fun y => ‖Z y - X y‖) x = ⟪v, dZ - dX⟫ := by
    rw [hv, real_inner_smul_left, ← div_eq_inv_mul, eq_div_iff (norm_pos_iff.mpr hn).ne']
    linarith only [hsq]
  rw [hd] at hl
  exact hl

/-- Along a differentiable family of rays, the first normal equation makes
the primitive equation equivalent to tangency at the last impact.
Here `r` is the output ray parameter (written `s` in the pointwise results). -/
theorem curve_last_tangency_iff
    (hq : HasDerivAt q dq x) (hU : HasDerivAt U dU x)
    (ht : HasDerivAt t dt x) (hX : HasDerivAt X dX x)
    (hp : HasDerivAt p dp x) (hW : HasDerivAt W dW x)
    (hr : HasDerivAt r ds x) (hZ : HasDerivAt Z dZ x)
    (hu : ∀ᶠ y in 𝓝 x, ‖U y‖ = 1) (hw : ∀ᶠ y in 𝓝 x, ‖W y‖ = 1)
    (hi : ∀ᶠ y in 𝓝 x, X y = q y + t y • U y)
    (ho : ∀ᶠ y in 𝓝 x, Z y = p y + r y • W y)
    (hne : Z x ≠ X x) (hv : v = ‖Z x - X x‖⁻¹ • (Z x - X x))
    (hx : ⟪U x - v, dX⟫ = 0) :
    ⟪v - W x, dZ⟫ = 0 ↔
      HasDerivAt (fun y => t y + ‖Z y - X y‖ - r y) (⟪W x, dp⟫ - ⟪U x, dq⟫) x := by
  have hli := ray_component hq hU ht hX hu hi
  have hlo := ray_component hp hW hr hZ hw ho
  have hF : HasDerivAt (fun y => t y + ‖Z y - X y‖ - r y)
      (dt + ⟪v, dZ - dX⟫ - ds) x := (ht.add (chord_hasDerivAt hX hZ hne hv)).sub hr
  rw [last_tangency_iff rfl rfl hli hlo hx]
  exact ⟨fun he => he ▸ hF, fun h => hF.unique h⟩

end Curves

end Reflection

#print axioms Reflection.normal_sq
#print axioms Reflection.incidence_pos
#print axioms Reflection.incident_component
#print axioms Reflection.outgoing_component
#print axioms Reflection.specular
#print axioms Reflection.pfaff_iff
#print axioms Reflection.one_bounce_parameters
#print axioms Reflection.quadratic_invariant
#print axioms Reflection.gap_factor
#print axioms Reflection.leg_pos
#print axioms Reflection.two_bounce_iff
#print axioms Reflection.first_variation
#print axioms Reflection.last_tangency_iff
#print axioms Reflection.ray_component
#print axioms Reflection.chord_hasDerivAt
#print axioms Reflection.curve_last_tangency_iff
