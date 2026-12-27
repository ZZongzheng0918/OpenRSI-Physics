import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-!
PC-005966. Bounds for an unconditional finite likelihood and parity readout.

The measurement outcomes and spectral indices can be different finite types.
All probabilities, including those of failed or incomplete detections, enter
the normalization. At a zero-probability outcome the derivative is required
to vanish. Lean evaluates a real quotient with zero denominator as zero.

The transition from an optical experiment to a likelihood, its derivative,
and the spectral representation of its weighted slope are analytic inputs.
-/

namespace Fisher

open Real

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The full likelihood dominates the squared slope of any bounded statistic.
Here d is the derivative of p at the operating point. -/
theorem full_likelihood (p d w : ι → ℝ) (W : ℝ)
    (hp : ∀ i, 0 ≤ p i) (total : ∑ i, p i = 1)
    (support : ∀ i, p i = 0 → d i = 0)
    (weight : ∀ i, |w i| ≤ W) :
    (∑ i, d i * w i) ^ 2 ≤ W ^ 2 * ∑ i, d i ^ 2 / p i := by
  have localBound (i : ι) :
      (d i * w i) ^ 2 ≤ (W ^ 2 * p i) * (d i ^ 2 / p i) := by
    by_cases hi : p i = 0
    · simp [hi, support i hi]
    obtain ⟨lo, up⟩ := abs_le.mp (weight i)
    have hw : w i ^ 2 ≤ W ^ 2 := by
      nlinarith [mul_nonneg (sub_nonneg.mpr up) (show 0 ≤ W + w i by linarith)]
    calc
      _ = w i ^ 2 * d i ^ 2 := by ring
      _ ≤ W ^ 2 * d i ^ 2 := mul_le_mul_of_nonneg_right hw (sq_nonneg _)
      _ = _ := by field_simp
  have cs := Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul Finset.univ
    (r := fun i => d i * w i) (f := fun i => W ^ 2 * p i)
    (g := fun i => d i ^ 2 / p i)
    (fun i _ => mul_nonneg (sq_nonneg _) (hp i))
    (fun i _ => div_nonneg (sq_nonneg _) (hp i))
    (fun i _ => localBound i)
  rw [← Finset.mul_sum, total, mul_one] at cs
  exact cs

/-- Centering at the mean yields the weight variance in place of W².
The product form also covers zero variance without division. -/
theorem centered_likelihood (p d w : ι → ℝ) (center : ℝ)
    (hp : ∀ i, 0 ≤ p i) (massDerivative : ∑ i, d i = 0)
    (support : ∀ i, p i = 0 → d i = 0) :
    (∑ i, d i * w i) ^ 2 ≤
      (∑ i, p i * (w i - center) ^ 2) * ∑ i, d i ^ 2 / p i := by
  have localBound (i : ι) :
      (d i * (w i - center)) ^ 2 ≤
        (p i * (w i - center) ^ 2) * (d i ^ 2 / p i) := by
    by_cases hi : p i = 0
    · simp [hi, support i hi]
    apply le_of_eq
    field_simp
  have balance : (∑ i, d i * (w i - center)) = ∑ i, d i * w i := by
    simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, massDerivative,
      zero_mul, sub_zero]
  rw [← balance]
  exact Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul Finset.univ
    (fun i _ => mul_nonneg (hp i) (sq_nonneg _))
    (fun i _ => div_nonneg (sq_nonneg _) (hp i))
    (fun i _ => localBound i)

/-- The sine chord estimate after multiplication by a signed eigenvalue. -/
theorem signed_sine {N θ x : ℝ}
    (hN : 0 < N) (hθ : 0 < θ) (hmax : θ ≤ π / (2 * N))
    (hx : |x| ≤ N / 2) :
    (2 / π) * (2 * θ) * x ^ 2 ≤ x * sin (2 * θ * x) := by
  have bound : θ * N ≤ π / 2 := by
    linarith [(le_div_iff₀ (show 0 < 2 * N by positivity)).mp hmax]
  obtain ⟨hlo, hhi⟩ := abs_le.mp hx
  calc
    _ = x * (2 / π * (2 * θ * x)) := by ring
    _ ≤ _ := by
      rcases le_total 0 x with pos | neg
      · have top : 2 * θ * x ≤ π / 2 := by
          linarith [mul_le_mul_of_nonneg_left hhi hθ.le]
        exact mul_le_mul_of_nonneg_left
          (Real.mul_le_sin (by positivity) top) pos
      · have bot : -(π / 2) ≤ 2 * θ * x := by
          linarith [mul_le_mul_of_nonneg_left hlo hθ.le]
        have hz : 2 * θ * x ≤ 0 :=
          mul_nonpos_of_nonneg_of_nonpos (by positivity) neg
        exact mul_le_mul_of_nonpos_left (Real.sin_le_mul bot hz) neg

/-- Normalization of the nonnegative spectral weights is not needed. -/
theorem parity_slope (ρ x : κ → ℝ) {N θ : ℝ}
    (hρ : ∀ j, 0 ≤ ρ j) (hx : ∀ j, |x j| ≤ N / 2)
    (hN : 0 < N) (hθ : 0 < θ) (hmax : θ ≤ π / (2 * N)) :
    (2 / π) * θ * (4 * ∑ j, ρ j * x j ^ 2)
      ≤ 2 * ∑ j, ρ j * x j * sin (2 * θ * x j) := by
  simp only [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro j _
  have hj := mul_le_mul_of_nonneg_left
    (signed_sine hN hθ hmax (hx j)) (hρ j)
  linarith

/-- The lower bound for arbitrary outcome weights with a certified slope.
The factor gain can describe attenuation. The slope assumption is one-sided. -/
theorem parity_information (p d w : ι → ℝ) (ρ x : κ → ℝ) {N θ W gain : ℝ}
    (hp : ∀ i, 0 ≤ p i) (total : ∑ i, p i = 1)
    (support : ∀ i, p i = 0 → d i = 0)
    (weight : ∀ i, |w i| ≤ W) (hW : 0 < W)
    (hρ : ∀ j, 0 ≤ ρ j) (hx : ∀ j, |x j| ≤ N / 2)
    (hN : 0 < N) (hθ : 0 < θ) (hmax : θ ≤ π / (2 * N))
    (hgain : 0 ≤ gain)
    (slope : gain * (2 * ∑ j, ρ j * x j * sin (2 * θ * x j)) ≤
      |∑ i, d i * w i|) :
    (gain * ((2 / π) * θ * (4 * ∑ j, ρ j * x j ^ 2)) / W) ^ 2
      ≤ ∑ i, d i ^ 2 / p i := by
  have hn : 0 ≤ ∑ j, ρ j * x j ^ 2 :=
    Finset.sum_nonneg fun j _ => mul_nonneg (hρ j) (sq_nonneg _)
  have lower := le_trans (mul_le_mul_of_nonneg_left
    (parity_slope ρ x hρ hx hN hθ hmax) hgain) slope
  have sq := pow_le_pow_left₀ (by positivity) lower 2
  rw [sq_abs] at sq
  rw [div_pow, div_le_iff₀ (by positivity), mul_comm (∑ i, d i ^ 2 / p i)]
  exact le_trans sq (full_likelihood p d w W hp total support weight)

/-- Differential support condition from two-sided differentiability and
nonnegativity of an outcome probability as a function of phase. -/
theorem zero_derivative {f : ℝ → ℝ} {θ d : ℝ}
    (nonneg : ∀ t, 0 ≤ f t) (hf : HasDerivAt f d θ)
    (zero : f θ = 0) : d = 0 := by
  have hmin : IsLocalMin f θ :=
    Filter.Eventually.of_forall fun t => show f θ ≤ f t by
      rw [zero]
      exact nonneg t
  exact hmin.hasDerivAt_eq_zero hf

/-- A lower operating edge θ N ≥ β and an ideal information floor
F ≥ c N² turn the preceding bound into a fraction of F. -/
theorem retained_fraction {β θ N c F I W gain : ℝ}
    (hb : 0 ≤ β) (hc : 0 ≤ c) (edge : β ≤ θ * N)
    (floor : c * N ^ 2 ≤ F)
    (bound : (gain * ((2 / π) * θ * F) / W) ^ 2 ≤ I) :
    (gain * (2 / π) * β / W) ^ 2 * c * F ≤ I := by
  have hF : 0 ≤ F := le_trans (mul_nonneg hc (sq_nonneg _)) floor
  have aux : β ^ 2 * c ≤ θ ^ 2 * F := by
    calc
      β ^ 2 * c ≤ (θ * N) ^ 2 * c :=
        mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hb edge 2) hc
      _ = θ ^ 2 * (c * N ^ 2) := by ring
      _ ≤ θ ^ 2 * F := mul_le_mul_of_nonneg_left floor (sq_nonneg _)
  calc
    _ = ((gain * (2 / π) / W) ^ 2 * F) * (β ^ 2 * c) := by ring
    _ ≤ ((gain * (2 / π) / W) ^ 2 * F) * (θ ^ 2 * F) :=
      mul_le_mul_of_nonneg_left aux (mul_nonneg (sq_nonneg _) hF)
    _ = (gain * ((2 / π) * θ * F) / W) ^ 2 := by ring
    _ ≤ I := bound

#print axioms centered_likelihood
#print axioms zero_derivative
#print axioms retained_fraction
#print axioms full_likelihood
#print axioms signed_sine
#print axioms parity_slope
#print axioms parity_information

end Fisher
