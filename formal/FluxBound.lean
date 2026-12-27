import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Basic.Real.Basic

/-!
# Local and aggregate semidefinite certificates (PC-5523)

These lemmas formalize the sector for every real projection of an element,
the spectral interval of the explicit 2 by 2 block, and the scalar closure
of the lifted certificate. The moment and mesh constructions are in the paper.
-/

namespace FluxBound

/-- Every projection of s = d g satisfies the one-sided sector condition. -/
theorem sector (d g : ℝ) (hd : 0 ≤ d) (hu : d ≤ 1 / 3) :
    0 ≤ d * g * g - 3 * (d * g)^2 := by
  have h1 : 0 ≤ 1 - 3*d := by linarith
  have h2 := mul_nonneg (mul_nonneg hd h1) (sq_nonneg g)
  nlinarith only [h2]

/-- Order comparison from a squared estimate and a nonnegative upper bound. -/
private theorem sqrt_comparison (u v : ℝ) (hv : 0 ≤ v) (hh : u^2 ≤ v^2) :
    u ≤ v := by
  by_contra! h
  have h1 : 0 < u - v := by linarith
  have h2 : 0 < u + v := by linarith
  nlinarith only [mul_pos h1 h2, hh]

/-- M = (5/4) I + [[a,b],[b,-a]] lies in [I/2,2I]. -/
theorem block (a b x y : ℝ) (hab : a^2+b^2 ≤ (3/4:ℝ)^2) :
    let q := (5/4:ℝ)*(x^2+y^2) + a*(x^2-y^2) + 2*b*x*y
    (x^2+y^2)/2 ≤ q ∧ q ≤ 2*(x^2+y^2) := by
  let u := a*(x^2-y^2) + 2*b*x*y
  let v := (3/4:ℝ)*(x^2+y^2)
  have hv : 0 ≤ v := by
    dsimp [v]
    nlinarith [sq_nonneg x,sq_nonneg y]
  have hid :
      u^2 + (b*(x^2-y^2)-2*a*x*y)^2 = (a^2+b^2)*(x^2+y^2)^2 := by
    dsimp [u]
    ring
  have hu : u^2 ≤ v^2 := by
    dsimp [v]
    nlinarith only [hid, sq_nonneg (b*(x^2-y^2)-2*a*x*y),
      mul_le_mul_of_nonneg_right hab (sq_nonneg (x^2+y^2))]
  have h1 := sqrt_comparison u v hv hu
  have h2 := sqrt_comparison (-u) v hv (by simpa only [neg_sq] using hu)
  dsimp [u,v] at h1 h2
  dsimp
  constructor <;> linarith only [h1,h2]

/-- If v and s denote squared energies, the equilibrium Cauchy bound,
including the zero-energy case, gives v ≤ s. -/
theorem equilibrium (v s : ℝ) (hs : 0 ≤ s) (h : v^2 ≤ v*s) :
    v ≤ s := by
  by_contra! h1
  have hp : 0 < v := by linarith
  nlinarith only [mul_pos hp (sub_pos.mpr h1),h]

/-- Scalar closure of the moment bound. V,D are squared unweighted
gradient and flux norms, T,S their squared M-norms. A is the cross term.
J is the lifted change of readout, U the lifted objective. -/
theorem certificate (V D T S A R E h a b J U : ℝ)
    (hD : 0 ≤ D) (hV : V^2 ≤ V*D)
    (hT : T ≤ 2*V) (hS : D ≤ 2*S) (hA : A^2 ≤ T*S)
    (hh : 0 ≤ h) (hh2 : h^2 = 2*S)
    (hr : 0 ≤ R) (he : 0 ≤ E)
    (ha : a^2 ≤ R^2*D) (hb : b^2 ≤ E^2*V)
    (hj : J ≤ A-3*S+a+b) (hu : U ≤ 15/64+(7/4)*J) :
    U ≤ 15/64 + (7/8)*(R+E)^2 := by
  have hv := equilibrium V D hD hV
  have hs : 0 ≤ S := by linarith
  have ht : T ≤ 4*S := by linarith
  have h1 := sqrt_comparison A (2*S) (by linarith)
    (by nlinarith only [hA, mul_le_mul_of_nonneg_right ht hs])
  have hd : D ≤ h^2 := by linarith
  have hv' : V ≤ h^2 := by linarith
  have h2 := sqrt_comparison a (R*h) (mul_nonneg hr hh)
    (by nlinarith only [ha, mul_le_mul_of_nonneg_left hd (sq_nonneg R)])
  have h3 := sqrt_comparison b (E*h) (mul_nonneg he hh)
    (by nlinarith only [hb, mul_le_mul_of_nonneg_left hv' (sq_nonneg E)])
  nlinarith only [hh2,hj,hu,h1,h2,h3,sq_nonneg (h-(R+E))]

/-- A rationally rounded clip. If 0 ≤ r ≤ L and the displacement d
has squared norm at most L², the multiplier λ=r/L produces a block
with squared displacement at most r² and squared error at most (L-r)². -/
theorem clip (d₂ r L k : ℝ) (hd : d₂ ≤ L^2) (hl : k * L = r) :
    k^2 * d₂ ≤ r^2 ∧ (1 - k)^2 * d₂ ≤ (L - r)^2 := by
  rw [← hl]
  constructor
  · simpa only [mul_pow] using mul_le_mul_of_nonneg_left hd (sq_nonneg k)
  · have h : L - k * L = (1 - k) * L := by ring
    rw [h, mul_pow]
    exact mul_le_mul_of_nonneg_left hd (sq_nonneg _)

/-- The quadratic readout is majorized by its supporting affine function
at the feasible split design. The argument applies to lifted columns too. -/
theorem tangent (x u : ℝ) :
    2*x*u - u^2 ≤ (15/64)*x^2 + (7/4)*x*(u-x/8) := by
  nlinarith only [sq_nonneg (u - x/8)]

#print axioms clip
#print axioms tangent
#print axioms sector
#print axioms block
#print axioms equilibrium
#print axioms certificate
end FluxBound
