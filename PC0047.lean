import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination

/-!
Algebra and real estimates for smooth counterstreaming null dust.
The differential identities take the indicated first derivatives as arguments.
The existence and continuation argument is given in the paper.
-/

namespace Counterstream
open Filter Topology

/-- Cancellation in the v derivative of m_u + g F/(2L). -/
theorem mass_constraint (B k L g F Fr j : ℝ) (hB : 0 < B) (hk : 0 < k) (hL : 0 < L) :
    -(j * (-k * g / (B * L))) / (2 * k ^ 2) +
      g * ((Fr * (k * F) + (-2 / B) * (j / (2 * k))) * L - F * (k * L * Fr)) /
      (2 * L ^ 2) = 0 := by
  field_simp
  ring

/-- Cancellation in the v derivative of r_u + L. -/
theorem radius_constraint (B k L g F Fr ru mu : ℝ) (hB : 0 < B) (hL : 0 < L) :
    (-k * g / (B * L)) * F + k * (Fr * ru + (-2 / B) * mu) + k * L * Fr =
      k * Fr * (ru + L) + k * (-2 / B) * (mu + g * F / (2 * L)) := by
  field_simp
  ring

/-- The vv component of the radius Hessian. -/
theorem hessian_vv (B k L F Fr j kv : ℝ) (hB : 0 < B) (hk : 0 < k) (hL : 0 < L) :
    kv * F + k * (Fr * (k * F) + (-2 / B) * (j / (2 * k))) -
      ((2 * kv * L + 2 * k * (k * L * Fr)) / (2 * k * L)) * (k * F) =
      -j / B := by
  field_simp
  ring

/-- Lower bound on the warped product Kretschmann scalar after
substitution of H_uu, H_vv, with H_uv denoted by P. -/
theorem curvature_bound (n r a B g j P S ψ : ℝ) (hn : 1 ≤ n)
    (hr : 0 < r) (ha : 0 < a) (hB : 0 < B) :
    8 * n * g * j / (r * B * a)^2 ≤
      S^2 + (4 * n / r^2) * (2 * ((-g / B) * (-j / B) + P^2) / a^2)
        + 2 * n * (n - 1) * ψ^2 := by
  have hn0 : 0 ≤ n := by linarith
  have hn1 : 0 ≤ n - 1 := by linarith
  have h : 0 ≤ S^2 + (8 * n * P^2) / (r * a)^2 + 2 * n * (n - 1) * ψ^2 := by
    positivity
  apply sub_nonneg.mp
  convert h using 1
  field_simp
  ring

/-- The first-support level times the largest possible inverse-L factor. -/
theorem bootstrap_margin (x : ℝ) :
    Real.exp (-(3 / 2) * x) * Real.exp ((9 / 8) * x) = Real.exp (-(3 / 8) * x) := by
  rw [← Real.exp_add]
  congr 1
  ring

/-- Even the weaker exponential tail floor gives unbounded curvature.
Here d = r B a, x = (surface gravity) times (advanced time). -/
theorem amplification (x c C d j : ℝ) (hc : 0 < c) (hC : 0 < C) (hd : 0 < d)
    (hj : c * Real.exp (-(1 / 8) * x) ≤ j)
    (hd' : d ≤ C * Real.exp (-(7 / 8) * x)) :
    c / C^2 * Real.exp (x / 8) ≤ Real.exp (-(3 / 2) * x) * j / d^2 := by
  have hexp : Real.exp (x / 8) * (Real.exp (-(7 / 8) * x))^2 =
      Real.exp (-(3 / 2) * x) * Real.exp (-(1 / 8) * x) := by
    rw [pow_two, ← Real.exp_add, ← Real.exp_add, ← Real.exp_add]
    congr 1
    ring
  calc
    _ = Real.exp (-(3 / 2) * x) * (c * Real.exp (-(1 / 8) * x)) /
        (C * Real.exp (-(7 / 8) * x))^2 := by
        rw [mul_pow]
        have he : 0 < Real.exp (-(7 / 8) * x) := Real.exp_pos _
        field_simp at hexp ⊢
        linear_combination hexp
    _ ≤ Real.exp (-(3 / 2) * x) * (c * Real.exp (-(1 / 8) * x)) / d^2 := by
        exact div_le_div_of_nonneg_left (by positivity) (by positivity)
          ((sq_le_sq₀ hd.le (by positivity)).2 hd')
    _ ≤ _ := by
        exact div_le_div_of_nonneg_right
          (mul_le_mul_of_nonneg_left hj (Real.exp_pos _).le) (sq_nonneg _)

/-- Divergence along a sequence or a real-parameter family once the geometric
bounds hold. The positive dimensional prefactor can be dropped. -/
theorem curvature_escape {α : Type*} {l : Filter α} (x d j K : α → ℝ)
    (c C : ℝ) (hc : 0 < c) (hC : 0 < C) (hx : Tendsto x l atTop)
    (h : ∀ᶠ t in l, 0 < d t ∧ c * Real.exp (-(1 / 8) * x t) ≤ j t ∧
        d t ≤ C * Real.exp (-(7 / 8) * x t) ∧
        Real.exp (-(3 / 2) * x t) * j t / (d t)^2 ≤ K t) :
    Tendsto K l atTop := by
  have ht : Tendsto (fun t => x t / 8) l atTop := by
    simp only [div_eq_mul_inv]
    exact hx.atTop_mul_const (by norm_num)
  have hg : Tendsto (fun t => c / C^2 * Real.exp (x t / 8)) l atTop :=
    (Real.tendsto_exp_atTop.comp ht).const_mul_atTop (by positivity)
  refine tendsto_atTop_mono' l ?_ hg
  filter_upwards [h] with t h₀
  exact (amplification _ _ _ _ _ hc hC h₀.1 h₀.2.1 h₀.2.2.1).trans h₀.2.2.2

#print axioms mass_constraint
#print axioms radius_constraint
#print axioms hessian_vv
#print axioms curvature_bound
#print axioms bootstrap_margin
#print axioms amplification
#print axioms curvature_escape
end Counterstream
