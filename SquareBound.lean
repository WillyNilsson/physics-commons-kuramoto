import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

namespace KuramotoSquares

/-- The exact expansion of the first Fourier determinant before accounting
    for the opposite-corner edges. -/
theorem fourier_identity (p q r t : ℝ) :
    ((p-r)^2+(t-q)^2)^2-(p+r)^2*(p-r)^2-(q+t)^2*(t-q)^2 =
    2*(p-r)^2*(t-q)^2-4*p*r*(p-r)^2-4*q*t*(t-q)^2 := by ring

/-- The strictly positive first Fourier minor implies the 5/2
    cross-degree bound, including the cost of opposite-corner edges.
    Here o denotes (smaller mass / larger mass) times their density
    on the smaller square. -/
theorem degree_bound (p q r t u v s o : ℝ)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hr : 0 ≤ r) (ht : 0 ≤ t)
    (hp1 : p ≤ 1) (hq1 : q ≤ 1) (hr1 : r ≤ 1) (ht1 : t ≤ 1)
    (hu : 0 < u) (hv : 0 < v) (hu1 : u ≤ 1) (hv1 : v ≤ 1)
    (hs : 0 ≤ s) (ho : 0 ≤ o) (hs2 : s^2=u^2+v^2)
    (hdet : o*s^3+2*(p*r)*u^2+2*(q*t)*v^2 < u^2*v^2) :
    p+q+r+t+o < 5/2 := by
  have hsu : u ≤ s := by nlinarith [sq_nonneg v]
  have huv : u*v ≤ s := by nlinarith [mul_nonneg hu.le (sub_nonneg.mpr hv1)]
  have hsum : 2*u*v ≤ s^2 := by nlinarith [sq_nonneg (u-v)]
  have hc : 2*u^2*v^2 ≤ s^3 := by
    nlinarith [mul_le_mul_of_nonneg_right hsum hs,
               mul_le_mul_of_nonneg_left huv (show 0 ≤ 2*u*v by positivity)]
  have uu : u^2 ≤ 1 := by nlinarith [mul_nonneg (sub_nonneg.mpr hu1) (show 0 ≤ 1+u by positivity)]
  have vv : v^2 ≤ 1 := by nlinarith [mul_nonneg (sub_nonneg.mpr hv1) (show 0 ≤ 1+v by positivity)]
  have hsmall : (2*(p*r+q*t+o))*(u^2*v^2) < 1*(u^2*v^2) := by
    nlinarith [mul_le_mul_of_nonneg_left hc ho,
      mul_le_mul_of_nonneg_left vv (show 0 ≤ 2*(p*r)*u^2 by positivity),
      mul_le_mul_of_nonneg_left uu (show 0 ≤ 2*(q*t)*v^2 by positivity)]
  have hs' : 2*(p*r+q*t+o) < 1 := by
    by_contra! hn
    exact (not_le_of_gt hsmall) (mul_le_mul_of_nonneg_right hn (by positivity))
  nlinarith [mul_nonneg (sub_nonneg.mpr hp1) (sub_nonneg.mpr hr1),
             mul_nonneg (sub_nonneg.mpr hq1) (sub_nonneg.mpr ht1)]

#print axioms fourier_identity
#print axioms degree_bound
end KuramotoSquares
