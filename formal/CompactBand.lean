import Mathlib.Analysis.Real.Sqrt
import Mathlib.Topology.Order.Compact
import Mathlib.Tactic.Linarith

/-!
PC-014985. Compact-band part of the convergence argument.

K is a closed subannulus bounded by a marked oval and an initial oval.
D is the energy difference from the marked oval, with the sign chosen
to be nonnegative on K. T is the time-one map in the time direction
used in the argument. The ODE proof supplies invariance, monotonicity
and strict decrease in one time unit for positive D.
-/

namespace Hidden

/-- Every continuous-time trajectory in the compact band enters a
prescribed open neighborhood of the target permanently, at a time
bounded uniformly over all trajectories. -/
theorem compact_band {X : Type*} [TopologicalSpace X] {K U : Set X}
    {D : X → ℝ} {T : X → X} (hK : IsCompact K) (hU : IsOpen U)
    (hD : Continuous D) (hT : Continuous T)
    (nonneg : ∀ x ∈ K, 0 ≤ D x)
    (target : ∀ x ∈ K, D x = 0 → x ∈ U)
    (drop : ∀ x ∈ K, 0 < D x → D (T x) < D x) :
    ∃ N : ℕ, ∀ f : ℝ → X, (∀ t : ℝ, 0 ≤ t → f t ∈ K) →
      (∀ t : ℝ, 0 ≤ t → f (t+1) = T (f t)) →
      (∀ s t : ℝ, 0 ≤ s → s ≤ t → D (f t) ≤ D (f s)) →
      ∀ t : ℝ, (N : ℝ) ≤ t → f t ∈ U := by
  by_cases hex : (K ∩ Uᶜ).Nonempty
  · obtain ⟨a, ha, hmin⟩ :=
      (hK.inter_right hU.isClosed_compl).exists_isMinOn hex hD.continuousOn
    have ha0 : 0 < D a := lt_of_le_of_ne (nonneg a ha.1) (by
      intro hz
      exact ha.2 (target a ha.1 hz.symm))
    let S := K ∩ {x : X | D a ≤ D x}
    have hs : IsCompact S := hK.inter_right (isClosed_le continuous_const hD)
    have hc : Continuous (fun x => D x - D (T x)) := hD.sub (hD.comp hT)
    obtain ⟨b, hb, hd⟩ := hs.exists_isMinOn ⟨a, ha.1, show D a ≤ D a from le_rfl⟩ hc.continuousOn
    let δ := D b - D (T b)
    have hδ : 0 < δ := sub_pos.mpr (drop b hb.1 (lt_of_lt_of_le ha0 hb.2))
    obtain ⟨m, _, hmax⟩ := hK.exists_isMaxOn ⟨a, ha.1⟩ hD.continuousOn
    obtain ⟨N, hN⟩ := exists_nat_gt (D m / δ)
    have large := (div_lt_iff₀ hδ).mp hN
    refine ⟨N, ?_⟩
    intro f stay step mono t ht
    have ht0 : 0 ≤ t := le_trans (Nat.cast_nonneg N) ht
    by_contra hout
    have hlow : D a ≤ D (f t) := hmin ⟨stay t ht0, hout⟩
    have bound : ∀ n : ℕ, (n : ℝ) ≤ t →
        D (f n) + (n : ℝ) * δ ≤ D m := by
      intro n
      induction n with
      | zero =>
        intro _
        simpa using (show D (f 0) ≤ D m from hmax (stay 0 le_rfl))
      | succ n ih =>
        intro hnext
        rw [Nat.cast_succ] at hnext ⊢
        have hn : (n : ℝ) ≤ t := by linarith
        have hn0 : 0 ≤ (n : ℝ) := Nat.cast_nonneg n
        have hmem : f n ∈ S := ⟨stay n hn0, le_trans hlow (mono n t hn0 hn)⟩
        have hstep : δ ≤ D (f n) - D (T (f n)) := hd hmem
        rw [step n hn0]
        linarith [ih hn]
    linarith [bound N ht, nonneg (f N) (stay N (Nat.cast_nonneg N))]
  · refine ⟨0, ?_⟩
    intro f stay _ _ t ht
    have ht0 : 0 ≤ t := by simpa using ht
    by_contra hout
    exact hex ⟨f t, stay t ht0, hout⟩

#print axioms compact_band

end Hidden
