import Mathlib

namespace AIv1

/-- Expansion of a squared incidence sum: the cross terms record overlap.
    Taking a e c = h(c) * 1_{e ∈ c} gives the signed-cycle formula. -/
theorem overlap_identity {E C : Type*} [Fintype E] [Fintype C]
    (a : E → C → ℤ) :
    (∑ e, (∑ c, a e c)^2) =
      ∑ c, ∑ d, ∑ e, a e c * a e d := by
  calc
    (∑ e, (∑ c, a e c)^2) = ∑ e, ∑ c, ∑ d, a e c * a e d := by
      simp only [pow_two, Finset.sum_mul, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro e _
      apply Finset.sum_congr rfl
      intro c _
      apply Finset.sum_congr rfl
      intro d _
      exact mul_comm _ _
    _ = ∑ c, ∑ e, ∑ d, a e c * a e d := Finset.sum_comm
    _ = ∑ c, ∑ d, ∑ e, a e c * a e d := by
      apply Finset.sum_congr rfl
      intro c _
      exact Finset.sum_comm

/-- The algebraic core of the second-order dual correction; this does not
    prove the analytic remainder estimate in the Ihara theorem. -/
theorem quadratic_correction (r d : ℝ) :
    r*d + d^2/2 = -r^2/2 + (d+r)^2/2 := by
  ring

end AIv1
