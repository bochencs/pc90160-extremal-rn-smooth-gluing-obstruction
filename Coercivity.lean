import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Pointwise polar identities, record slope estimates, and the integrated
monotonicity comparison for the jump-to-record obstruction over ℝ and ℂ.
Check via `python3 -B verify_pc90160.py` or `lake build`.
-/

namespace PC90160

open Set

/-- In a rotated frame let F = s, F' = d+i w. Then d is the derivative
of s=|F|, w=s θ' and m is the cumulative energy. Form the jet of
m F - (s² F)'/3. The electromagnetic integral is estimated separately. -/
noncomputable def polarJet (s d w m : ℝ) : ℂ :=
  (m : ℂ) * s - ((1/3 : ℝ) : ℂ) *
    (((2*s*d : ℝ) : ℂ) * s + ((s^2 : ℝ) : ℂ) * (⟨d,w⟩ : ℂ))

theorem polar_components (s d w m : ℝ) :
    (polarJet s d w m).re = s * (m - s*d) ∧
    (polarJet s d w m).im = -(s^2*w)/3 := by
  simp only [polarJet, Complex.sub_re, Complex.sub_im, Complex.mul_re, Complex.mul_im,
    Complex.add_re, Complex.add_im, Complex.ofReal_re, Complex.ofReal_im]
  constructor <;> ring

/-- Euclidean length conservation in the rotated frame. -/
theorem rotation (x y p q s d w : ℝ) (hs : 0 < s)
    (hsq : s^2 = x^2+y^2) (hd : s*d = x*p+y*q) (hw : s*w = x*q-y*p) :
    d^2 + w^2 = p^2+q^2 := by
  apply mul_left_cancel₀ (pow_ne_zero 2 hs.ne')
  calc
    s^2*(d^2+w^2) = (s*d)^2 + (s*w)^2 := by ring
    _ = s^2*(p^2+q^2) := by rw [hd, hw, hsq]; ring

/-- The observed residual and the electromagnetic correction can be
estimated together before projecting. -/
theorem remove_correction {s d w m : ℝ} (C : ℂ)
    (h : ‖polarJet s d w m + C‖ + ‖C‖ ≤ s*m/16) :
    ‖polarJet s d w m‖ ≤ s*m/16 := by
  have hh := norm_sub_le (polarJet s d w m + C) C
  rw [add_sub_cancel_right] at hh
  exact hh.trans h

theorem record_bounds {s d w m : ℝ} (hs : 0 < s)
    (h : ‖polarJet s d w m‖ ≤ s*m/16) :
    |m - s*d| ≤ m/16 ∧ |s*w| ≤ 3*m/16 := by
  have hr := (Complex.abs_re_le_norm (polarJet s d w m)).trans h
  have hi := (Complex.abs_im_le_norm (polarJet s d w m)).trans h
  rw [(polar_components s d w m).1, abs_mul, abs_of_pos hs] at hr
  rw [(polar_components s d w m).2, abs_div, abs_neg, abs_of_pos (by norm_num : (0:ℝ)<3),
    sq, mul_assoc, abs_mul, abs_of_pos hs] at hi
  constructor <;> apply (mul_le_mul_iff_right₀ hs).mp <;> linarith

/-- The slope is positive, and m'=d²+w² satisfies 2 s m' ≤ 3 m d. -/
theorem record_slope {s d w m : ℝ} (hs : 0 < s) (hm : 0 < m)
    (h : ‖polarJet s d w m‖ ≤ s*m/16) :
    0 < d ∧ 2*s*(d^2+w^2) ≤ 3*m*d := by
  obtain ⟨hr,hi⟩ := record_bounds hs h
  obtain ⟨h₁,h₂⟩ := abs_le.mp hr
  obtain ⟨h₃,h₄⟩ := abs_le.mp hi
  have hd : 0 < s*d := by linarith
  have hsq := mul_nonneg (sub_nonneg.mpr h₄) (sub_nonneg.mpr h₃)
  have hcap := mul_nonneg (show 0 ≤ 17*m/16-s*d by linarith) hd.le
  have hfloor := mul_nonneg (show 0 ≤ s*d-15*m/16 by linarith) hm.le
  refine ⟨pos_of_mul_pos_right hd hs.le, (mul_le_mul_iff_right₀ hs).mp ?_⟩
  linarith only [hsq, hcap, hfloor, sq_nonneg m]

/-- The logarithmic-derivative estimate integrated on any record interval.
This uses m² / s³ to avoid a square root. The premises give the polar
decomposition of F' and the corrected residual bound along that interval. -/
theorem ratio_antitone {a b : ℝ} {s d w m : ℝ → ℝ}
    (hs : ∀ x ∈ Icc a b, 0 < s x) (hm : ∀ x ∈ Icc a b, 0 < m x)
    (ds : ∀ x ∈ Icc a b, HasDerivAt s (d x) x)
    (dm : ∀ x ∈ Icc a b, HasDerivAt m (d x ^ 2 + w x ^ 2) x)
    (h : ∀ x ∈ Icc a b, ‖polarJet (s x) (d x) (w x) (m x)‖ ≤ s x*m x/16) :
    AntitoneOn (fun x => m x ^ 2 / s x ^ 3) (Icc a b) := by
  have hd : ∀ x ∈ Icc a b, HasDerivAt (fun y => m y ^ 2 / s y ^ 3)
      ((2*m x*(d x^2+w x^2)*s x^3 - m x^2*(3*s x^2*d x)) / (s x^3)^2) x := by
    intro x hx
    simpa using (((dm x hx).fun_pow 2).fun_div ((ds x hx).fun_pow 3)
      (pow_ne_zero 3 (hs x hx).ne'))
  apply antitoneOn_of_deriv_nonpos (convex_Icc a b)
  · exact fun x hx => (hd x hx).continuousAt.continuousWithinAt
  · exact fun x hx => (hd x (interior_subset hx)).differentiableAt.differentiableWithinAt
  intro x hx
  have hmem := interior_subset hx
  rw [(hd x hmem).deriv]
  apply div_nonpos_of_nonpos_of_nonneg _ (sq_nonneg _)
  have hineq := (record_slope (hs x hmem) (hm x hmem) (h x hmem)).2
  have hmul := mul_le_mul_of_nonneg_left hineq
    (mul_nonneg (hm x hmem).le (sq_nonneg (s x)))
  linarith only [hmul]


/-- A finite-scale consequence. If the final energy is at least the square of
the final amplitude (as follows by Cauchy-Schwarz on a segment of length at most
one), the product of the two endpoint amplitudes is controlled by the initial
slope squared. -/
theorem endpoint_comparison {a b : ℝ} {s d w m : ℝ → ℝ}
    (hab : a ≤ b)
    (hs : ∀ x ∈ Icc a b, 0 < s x) (hm : ∀ x ∈ Icc a b, 0 < m x)
    (ds : ∀ x ∈ Icc a b, HasDerivAt s (d x) x)
    (dm : ∀ x ∈ Icc a b, HasDerivAt m (d x ^ 2 + w x ^ 2) x)
    (h : ∀ x ∈ Icc a b, ‖polarJet (s x) (d x) (w x) (m x)‖ ≤ s x*m x/16)
    (hf : s b ^ 2 ≤ m b) :
    s a * s b ≤ 4 * d a ^ 2 := by
  have ha : a ∈ Icc a b := ⟨le_rfl, hab⟩
  have hb : b ∈ Icc a b := ⟨hab, le_rfl⟩
  have hi := ratio_antitone hs hm ds dm h ha hb hab
  have hlo : s b ≤ m b ^ 2 / s b ^ 3 := by
    apply (le_div_iff₀ (pow_pos (hs b hb) 3)).mpr
    calc
      s b * s b ^ 3 = (s b ^ 2)^2 := by ring
      _ ≤ m b ^ 2 := pow_le_pow_left₀ (sq_nonneg _) hf 2
  have hhi := (le_div_iff₀ (pow_pos (hs a ha) 3)).mp (hlo.trans hi)
  have hres := (abs_le.mp (record_bounds (hs a ha) (h a ha)).1).2
  have hr : m a ≤ 2 * s a * d a := by linarith [hm a ha]
  have hsq := pow_le_pow_left₀ (hm a ha).le hr 2
  apply (mul_le_mul_iff_right₀ (pow_pos (hs a ha) 2)).mp
  linarith only [hhi, hsq]

/-- First-hit propagation. It suffices to have positive slope at record
points after a strictly positive first hitting time. Every point on that
interval is then a record. -/
theorem first_hit_records {a b : ℝ} {s d : ℝ → ℝ} (ha : 0 < a)
    (hc : ContinuousOn s (Icc 0 b))
    (hfirst : ∀ y ∈ Ico 0 a, s y < s a)
    (hpos : ∀ x ∈ Icc a b, IsMaxOn s (Icc 0 x) x → HasDerivAt s (d x) x ∧ 0 < d x) :
    ∀ x ∈ Icc a b, IsMaxOn s (Icc 0 x) x := by
  intro x hx
  have hx0 := ha.trans_le hx.1
  obtain ⟨t,ht,hmax⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr hx0.le)
    (hc.mono (Icc_subset_Icc le_rfl hx.2))
  have hat : a ≤ t := by
    by_contra! hl
    exact (hfirst t ⟨ht.1, hl⟩).not_ge (hmax ⟨ha.le,hx.1⟩)
  rcases ht.2.eq_or_lt with he|hlt
  · exact he ▸ hmax
  have hrec : IsMaxOn s (Icc 0 t) t := fun y hy => hmax ⟨hy.1, hy.2.trans ht.2⟩
  obtain ⟨hd,hstrict⟩ := hpos t ⟨hat,ht.2.trans hx.2⟩ hrec
  have hlocal := hmax.isLocalMax (Icc_mem_nhds (ha.trans_le hat) hlt)
  exact (hstrict.ne' (hlocal.hasDerivAt_eq_zero hd)).elim

/-- Combined finite-scale result. Only at record points need one assume
the corrected complex jet estimate and the differential equations. -/
theorem comparison_from_records {a b : ℝ} {s d w m : ℝ → ℝ}
    (ha : 0 < a) (hab : a ≤ b) (hc : ContinuousOn s (Icc 0 b))
    (hfirst : ∀ y ∈ Ico 0 a, s y < s a)
    (h : ∀ x ∈ Icc a b, IsMaxOn s (Icc 0 x) x →
      0 < s x ∧ 0 < m x ∧ HasDerivAt s (d x) x ∧
      HasDerivAt m (d x ^ 2 + w x ^ 2) x ∧
      ‖polarJet (s x) (d x) (w x) (m x)‖ ≤ s x * m x / 16)
    (hf : s b ^ 2 ≤ m b) :
    s a * s b ≤ 4 * d a ^ 2 := by
  have hrec := first_hit_records (d := d) ha hc hfirst (by
    intro x hx hmax
    obtain ⟨hs,hm,ds,_,hjet⟩ := h x hx hmax
    exact ⟨ds,(record_slope hs hm hjet).1⟩)
  exact endpoint_comparison (s := s) (d := d) (w := w) (m := m) hab
    (fun x hx => (h x hx (hrec x hx)).1)
    (fun x hx => (h x hx (hrec x hx)).2.1)
    (fun x hx => (h x hx (hrec x hx)).2.2.1)
    (fun x hx => (h x hx (hrec x hx)).2.2.2.1)
    (fun x hx => (h x hx (hrec x hx)).2.2.2.2) hf

end PC90160
