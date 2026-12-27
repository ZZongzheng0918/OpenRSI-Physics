import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

/-!
# Two-copy localization for PC-1363

This supplement verifies two analytic steps in the family criterion. It is
independent of the registered fixed-bath theorem. We use a finite nonempty
index type and a general metric parameter space with a full-support measure.
-/

noncomputable section
namespace ThermalWitness
open MeasureTheory Filter Topology

/-- Weighted quadratic lifting of a strict l1 inequality. Strict slack
makes the construction work even when some residuals vanish. -/
theorem strict_l1_iff {ι : Type*} [Fintype ι] [Nonempty ι]
    (r : ι → ℝ) {t : ℝ} (ht : 0 < t) :
    (∑ i, |r i|) < t ↔
      ∃ p : ι → ℝ, (∀ i, 0 < p i) ∧ (∑ i, p i) = 1 ∧
        (∑ i, (r i)^2 / p i) < t^2 := by
  constructor
  · intro hs
    let c : ℝ := (t - ∑ i, |r i|) / (Fintype.card ι : ℝ)
    have hn : (0 : ℝ) < Fintype.card ι := by exact_mod_cast Fintype.card_pos
    have hc : 0 < c := div_pos (sub_pos.mpr hs) hn
    let p := fun i => (|r i| + c) / t
    have hp (i : ι) : 0 < p i := div_pos (by positivity) ht
    refine ⟨p, hp, ?_, ?_⟩
    · simp only [p, ← Finset.sum_div, Finset.sum_add_distrib, Finset.sum_const,
          Finset.card_univ, nsmul_eq_mul]
      rw [show (Fintype.card ι : ℝ) * c = t - ∑ i, |r i| from
            mul_div_cancel₀ _ hn.ne', add_sub_cancel, div_self ht.ne']
    · calc
        (∑ i, (r i)^2 / p i) ≤ ∑ i, |r i| * t := by
          apply Finset.sum_le_sum
          intro i _
          apply (div_le_iff₀ (hp i)).mpr
          rw [show |r i| * t * p i = |r i| * (|r i| + c) by
              dsimp [p]; field_simp]
          nlinarith [sq_abs (r i), mul_nonneg (abs_nonneg (r i)) hc.le]
        _ < t^2 := by rw [← Finset.sum_mul, sq]; exact mul_lt_mul_of_pos_right hs ht
  · rintro ⟨p, hp, hsum, hquad⟩
    have hbound : (∑ i, (2 * t * |r i| - t^2 * p i)) ≤
        ∑ i, (r i)^2 / p i := by
      apply Finset.sum_le_sum
      intro i _
      apply (le_div_iff₀ (hp i)).mpr
      nlinarith [sq_nonneg (|r i| - t * p i), sq_abs (r i)]
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, hsum] at hbound
    apply lt_of_mul_lt_mul_left _ ht.le
    nlinarith

/-- Any strict separation of two nonnegative kernel levels eventually
overcomes any finite remainder constant by taking an even power. -/
theorem geometric {a b c : ℝ} (hb : 0 ≤ b) (hba : b < a) (hc : 0 < c) (v : ℝ) :
    ∃ k : ℕ, b^(2*k) * v < a^(2*k) * c := by
  have ha : 0 < a := hb.trans_lt hba
  have hr : b/a < 1 := (div_lt_one ha).mpr hba
  have h0 : 0 ≤ b/a := div_nonneg hb ha.le
  have hq : (b/a)^2 < 1 := by nlinarith
  have lim := (tendsto_pow_atTop_nhds_zero_of_lt_one (sq_nonneg _) hq).mul_const v
  rw [zero_mul] at lim
  obtain ⟨k, hk⟩ := (lim.eventually_lt_const hc).exists
  change ((b/a)^2)^k * v < c at hk
  rw [← pow_mul, div_pow, div_mul_eq_mul_div, div_lt_iff₀ (by positivity)] at hk
  exact ⟨k, by rwa [mul_comm _ c]⟩

section Local
variable {X : Type*} [MetricSpace X] [MeasurableSpace X] [BorelSpace X]

/-- The diameter assumption can be achieved by a fixed rescaling of a bounded
Euclidean parameter set. The detector is a square of a polynomial there.
Positivity of the measure of each nonempty ball states full support. -/
theorem positive_iff_peak (μ : Measure X) [IsFiniteMeasure μ]
    (hμ : ∀ (x : X) (r : ℝ), 0 < r → 0 < μ.real (Metric.ball x r))
    (hd : ∀ x y : X, dist x y ≤ 1)
    (H : X → ℝ) (hH : Continuous H) {C : ℝ} (hC : 0 ≤ C) (hb : ∀ y, |H y| ≤ C) :
    (∃ x, 0 < H x) ↔ ∃ x : X, ∃ k : ℕ,
      0 < ∫ y, (1 - dist y x ^ 2) ^ (2*k) * H y ∂μ := by
  constructor
  · rintro ⟨x, hx⟩
    have ha : 0 < H x / 2 := by positivity
    have hn : {y | H x / 2 < H y} ∈ 𝓝 x :=
      (isOpen_lt continuous_const hH).mem_nhds (show H x / 2 < H x by linarith)
    obtain ⟨δ, hδ, hball⟩ := Metric.mem_nhds_iff.mp hn
    let r := min δ (1/2)
    have hr : 0 < r := lt_min hδ (by norm_num)
    have hr' : r ≤ 1/2 := min_le_right _ _
    let K := fun y => 1 - dist y x ^ 2
    have hK (y : X) : 0 ≤ K y := by
      dsimp [K]
      nlinarith [hd y x, show 0 ≤ dist y x from dist_nonneg]
    have hK' (y : X) : K y ≤ 1 := sub_le_self _ (sq_nonneg _)
    let a := 1 - (r/2)^2
    let b := 1 - r^2
    have h0 : 0 ≤ b := by dsimp [b]; nlinarith
    have hba : b < a := by dsimp [a, b]; nlinarith
    let U := Metric.ball x (r/2)
    have hU : 0 < μ.real U := hμ x _ (by positivity)
    have hm : MeasurableSet U := Metric.isOpen_ball.measurableSet
    obtain ⟨k, hk⟩ := geometric h0 hba (mul_pos hU ha) (μ.real Set.univ * C)
    let n := 2*k
    refine ⟨x, k, ?_⟩
    let f := fun y => K y ^ n * H y
    have hi : Integrable f μ := by
      apply (integrable_const C).mono'
      · exact (show Continuous f by unfold f K; fun_prop).aestronglyMeasurable
      · filter_upwards with y
        change ‖K y ^ n * H y‖ ≤ C
        rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (pow_nonneg (hK y) n)]
        exact (mul_le_of_le_one_left (abs_nonneg _) (pow_le_one₀ (hK y) (hK' y))).trans (hb y)
    let g := U.indicator (fun _ => a^n * (H x / 2))
    have hg : Integrable g μ := (integrable_const _).indicator hm
    have hlow (y : X) : g y - b^n * C ≤ f y := by
      have hnn := mul_nonneg (pow_nonneg h0 n) hC
      by_cases hy : y ∈ U
      · have hxy : dist y x < r/2 := Metric.mem_ball.mp hy
        have hh : H x / 2 < H y := hball (Metric.mem_ball.mpr
          (hxy.trans_le ((half_le_self hr.le).trans (min_le_left _ _))))
        have hky : a ≤ K y := by
          dsimp [a, K]
          nlinarith [show 0 ≤ dist y x from dist_nonneg]
        dsimp [g, f]
        rw [Set.indicator_of_mem hy]
        exact (sub_le_self _ hnn).trans (mul_le_mul (pow_le_pow_left₀ (h0.trans hba.le) hky n)
          hh.le ha.le (pow_nonneg (hK y) n))
      · dsimp [g, f]
        rw [Set.indicator_of_notMem hy, zero_sub]
        by_cases hy' : dist y x < r
        · have hh : H x / 2 < H y := hball (Metric.mem_ball.mpr
            (hy'.trans_le (min_le_left _ _)))
          exact (neg_nonpos.mpr hnn).trans (mul_nonneg (pow_nonneg (hK y) n) (ha.trans hh).le)
        · have hky : K y ≤ b := by dsimp [K,b]; nlinarith
          have hh := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (hK y) hky n) hC
          have hh' := mul_le_mul_of_nonneg_left (abs_le.mp (hb y)).1 (pow_nonneg (hK y) n)
          linarith
    have hp := integral_mono (hg.sub (integrable_const (b^n * C))) hi hlow
    change (∫ y, g y - b^n * C ∂μ) ≤ (∫ y, f y ∂μ) at hp
    rw [integral_sub hg (integrable_const _), integral_const] at hp
    unfold g at hp
    rw [integral_indicator_const _ hm, smul_eq_mul, smul_eq_mul] at hp
    apply lt_of_lt_of_le _ hp
    change b^n * (μ.real Set.univ * C) < a^n * (μ.real U * (H x / 2)) at hk
    linarith
  · rintro ⟨x, k, hk⟩
    by_contra! hnone
    exact hk.not_ge (integral_nonpos fun y => mul_nonpos_of_nonneg_of_nonpos
      (by rw [pow_mul]; positivity) (hnone y))

/-- A single quadratic test with one common interior vector detects a
strictly improving point of the entire parameter family. Only squares of
the individual residuals enter the integral. For population differences
one may take the common bound M = 1 and the threshold t = 2 ε. -/
theorem strict_l1_iff_integrated_peak {ι : Type*} [Fintype ι] [Nonempty ι]
    (μ : Measure X) [IsFiniteMeasure μ]
    (hμ : ∀ (x : X) (s : ℝ), 0 < s → 0 < μ.real (Metric.ball x s))
    (hd : ∀ x y : X, dist x y ≤ 1)
    (r : X → ι → ℝ) (hr : ∀ i, Continuous (fun x => r x i))
    {M : ℝ} (hb : ∀ x i, |r x i| ≤ M)
    {t : ℝ} (ht : 0 < t) :
    (∃ x, (∑ i, |r x i|) < t) ↔
      ∃ p : ι → ℝ, (∀ i, 0 < p i) ∧ (∑ i, p i) = 1 ∧
        ∃ x : X, ∃ k : ℕ,
          0 < ∫ y, (1 - dist y x ^ 2) ^ (2*k) *
            (t^2 - ∑ i, (r y i)^2 / p i) ∂μ := by
  have test (p : ι → ℝ) (hp : ∀ i, 0 < p i) :
      (∃ x, (∑ i, (r x i)^2 / p i) < t^2) ↔
        ∃ x : X, ∃ k : ℕ,
          0 < ∫ y, (1 - dist y x ^ 2) ^ (2*k) *
            (t^2 - ∑ i, (r y i)^2 / p i) ∂μ := by
    let H := fun x => t^2 - ∑ i, (r x i)^2 / p i
    let C := t^2 + ∑ i, M^2 / p i
    have hH : Continuous H := by
      unfold H
      fun_prop
    have hC : 0 ≤ C := add_nonneg (sq_nonneg _) (Finset.sum_nonneg
      (fun i _ => div_nonneg (sq_nonneg M) (hp i).le))
    have hB (x : X) : |H x| ≤ C := by
      unfold H C
      apply (abs_sub _ _).trans
      have hnonneg : 0 ≤ ∑ i, (r x i)^2 / p i := Finset.sum_nonneg
        (fun i _ => div_nonneg (sq_nonneg _) (hp i).le)
      rw [abs_of_nonneg (sq_nonneg t), abs_of_nonneg hnonneg]
      apply add_le_add le_rfl
      apply Finset.sum_le_sum
      intro i _
      apply div_le_div_of_nonneg_right _ (hp i).le
      exact (sq_abs (r x i)) ▸ pow_le_pow_left₀ (abs_nonneg _) (hb x i) 2
    have detect := positive_iff_peak μ hμ hd H hH hC hB
    simpa only [H, sub_pos] using detect
  constructor
  · rintro ⟨x, hx⟩
    obtain ⟨p, hp, hsum, hq⟩ := (strict_l1_iff (r x) ht).mp hx
    exact ⟨p, hp, hsum, (test p hp).mp ⟨x, hq⟩⟩
  · rintro ⟨p, hp, hsum, he⟩
    obtain ⟨x, hx⟩ := (test p hp).mpr he
    exact ⟨x, (strict_l1_iff (r x) ht).mpr ⟨p, hp, hsum, hx⟩⟩

end Local
end ThermalWitness

#print axioms ThermalWitness.strict_l1_iff
#print axioms ThermalWitness.geometric
#print axioms ThermalWitness.positive_iff_peak
#print axioms ThermalWitness.strict_l1_iff_integrated_peak
