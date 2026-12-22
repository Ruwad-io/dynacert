import Mathlib.Basic.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

set_option autoImplicit false
set_option maxHeartbeats 8000000
noncomputable section
namespace Learned

def run {M X : Type} (T : M → X → X) (x : X) : List M → X
  | [] => x
  | a :: w => run T (T a x) w

-- All coefficients of the following two sign tests are rational at use sites.
def test2 (a b d : ℝ) : Prop :=
  (0 ≤ a ∧ 0 ≤ b) ∨ (0 ≤ a ∧ b^2*d ≤ a^2) ∨ (0 ≤ b ∧ a^2 ≤ b^2*d)

theorem root2 (a b d : ℝ) (hd : 0 ≤ d) (ok : test2 a b d) :
    0 ≤ a + b * Real.sqrt d := by
  have sq : (b * Real.sqrt d)^2 = b^2*d := by rw [mul_pow, Real.sq_sqrt hd]
  rcases ok with h | h | h
  · exact add_nonneg h.1 (mul_nonneg h.2 (Real.sqrt_nonneg d))
  · have t : -(b * Real.sqrt d) ≤ a :=
      le_of_sq_le_sq (by rw [neg_sq, sq]; exact h.2) h.1
    linarith
  · have t : -a ≤ b * Real.sqrt d :=
      le_of_sq_le_sq (by rw [neg_sq, sq]; exact h.2) (mul_nonneg h.1 (Real.sqrt_nonneg d))
    linarith

def test4 (a b c f d e : ℝ) : Prop :=
  (test2 a b d ∧ test2 c f d) ∨
  (test2 a b d ∧ test2 (a^2+b^2*d-(c^2+f^2*d)*e) (2*(a*b-c*f*e)) d) ∨
  (test2 c f d ∧ test2 ((c^2+f^2*d)*e-(a^2+b^2*d)) (2*(c*f*e-a*b)) d)

theorem root4 (a b c f d e : ℝ) (hd : 0 ≤ d) (he : 0 ≤ e)
    (ok : test4 a b c f d e) :
    0 ≤ a + b * Real.sqrt d + (c + f * Real.sqrt d) * Real.sqrt e := by
  apply root2 _ _ _ he
  have sq (x y : ℝ) :
      (x + y * Real.sqrt d)^2 = x^2+y^2*d+2*x*y*Real.sqrt d := by
    calc
      _ = x^2+y^2*(Real.sqrt d)^2+2*x*y*Real.sqrt d := by ring
      _ = _ := by rw [Real.sq_sqrt hd]
  rcases ok with h | h | h
  · exact Or.inl ⟨root2 _ _ _ hd h.1, root2 _ _ _ hd h.2⟩
  · refine Or.inr (Or.inl ⟨root2 _ _ _ hd h.1, ?_⟩)
    rw [sq, sq]
    linarith only [root2 _ _ _ hd h.2]
  · refine Or.inr (Or.inr ⟨root2 _ _ _ hd h.1, ?_⟩)
    rw [sq, sq]
    linarith only [root2 _ _ _ hd h.2]

def wedge (l u y z : ℝ) : Prop :=
  0 ≤ y + z ∧ 0 ≤ y - l*(y+z) ∧ 0 ≤ u*(y+z) - y

theorem onWedge {l u y z : ℝ} (a b c : ℝ)
    (hx : wedge l u y z) (hc : 0 ≤ c)
    (hl : 0 ≤ a*l + b*(1-l)) (hu : 0 ≤ a*u + b*(1-u)) :
    0 ≤ c + a*y + b*z := by
  rcases le_total a b with h | h
  · linarith only [hc, mul_nonneg hu hx.1, mul_nonneg (sub_nonneg.mpr h) hx.2.2]
  · linarith only [hc, mul_nonneg hl hx.1, mul_nonneg (sub_nonneg.mpr h) hx.2.1]

theorem replaceNN {x y : ℝ} (hx : 0 ≤ x) (h : x = y) : 0 ≤ y := h ▸ hx
