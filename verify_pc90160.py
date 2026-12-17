#!/usr/bin/env python3
"""Offline exact checks for the PC-90160 manuscript.

Run with the specified Python 3.12 venv. SymPy and a previously compiled
Lean 4.35.0 / Mathlib installation are required. No lake, network or
installation steps. The Lean source is embedded for single-file use.
The analytic existence, continuation and remainder estimates are proved
in PROOF.md. This program checks identities, scales, moments and the final
record comparison. It does not claim a formal proof of the full theorem.
"""
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
from sympy import I, cancel, diff, expand, symbols

BASE = Path(__file__).resolve().parent
N = 1000


def require(condition, description):
    if not condition:
        raise AssertionError(description)


def check(name, residue):
    value = cancel(residue)
    if value != 0:
        raise AssertionError((name, value))


def deriv(expr, rules):
    return sum(diff(expr, x) * dx for x, dx in rules.items())


def check_fields():
    r, p, q, G, Q, e, l, n = symbols("r p q G Q e l n")
    z, Z, c, C, h, H = symbols("Phi Phibar chi chibar h hbar")
    T, V, J = symbols("T V J")  # null-constraint errors and t-charge error
    f = p*q/G
    m = r*(1-f)/2
    R = (G*(1-Q**2/r**2) - p*q)/r
    Ltv = 2*(p*q-G*(1-2*Q**2/r**2))/r**2 - c*H-C*h
    Av = 2*G*Q/r**2
    cv = -(q*c+p*h)/r + I*e*Av*z/2
    Cv = -(q*C+p*H)/r - I*e*Av*Z/2
    Qv = e*r**2*(z*H-Z*h)/(2*I)
    Qt = -e*r**2*(z*C-Z*c)/(2*I)
    # Dt obeys the product rule with the sum of the charges of the factors.
    Dt = {r:p, p:l*p-r*c*C+T, q:R, G:l*G, Q:Qt+J, n:Ltv,
          z:c, Z:C, h:cv-I*e*Av*z, H:Cv+I*e*Av*Z}
    Dv = {r:q, p:R, q:n*q-r*h*H+V, G:n*G, Q:Qv, l:Ltv,
          z:h, Z:H, c:cv, C:Cv}
    check("J_v", deriv(Qv, Dt)-deriv(Qt, Dv))
    check("T_v", deriv(R, Dt)-deriv(l*p-r*c*C, Dv)+q*T/r+2*G*Q*J/r**3)
    check("V_t", deriv(R, Dv)-deriv(n*q-r*h*H, Dt)+p*V/r)
    check("m_t", deriv(m, Dt)-p*Q**2/(2*r**2)-q*r*(r*c*C-T)/(2*G))
    check("m_v", deriv(m, Dv)-q*Q**2/(2*r**2)-p*r*(r*h*H-V)/(2*G))
    check("k_t", deriv(G/p, Dt)-G*(r*c*C-T)/p**2)
    check("P_v", deriv(p*z+r*c, Dv)-G*(2*m/r**3-Q**2/r**4+I*e*Q/r**2)*r*z)

    check("p exponent", R/p-(G/p)*(2*m/r**2-Q**2/r**3))
    check("endpoint mass invariant",
          (deriv(m, Dt) + diff(1/(2*r), r)*p).subs({T:0, c:0, C:0, Q:1}))
    check("endpoint f", (1-2*(1-1/(2*r))/r) - (1-1/r)**2)
    # First-order data psi=F(v), r=t+v. D and B are F' and its conjugate.
    F, W, D, B, S, Y, a = symbols("F Fbar D Dbar S Q2 a")
    m2 = (S-F*W/r)/2
    linear = {z:F/r, Z:W/r, c:-F/r**2, C:-W/r**2,
              h:D/r-F/r**2, H:B/r-W/r**2}
    check("m2_t", diff(m2, r) - (r**2*c*C/2).subs(linear))
    check("m2_v", deriv(m2, {S:D*B, r:1, F:D, W:B}) - (r**2*h*H/2).subs(linear))
    check("Q2_t", Qt.subs(linear))
    check("Q2_v", Qv.subs(linear) - e*(F*B-W*D)/(2*I))
    source = a*F*(2*a**2*m2/r**3-a**4*Y**2/r**4+I*e*a**2*Y/r**2)
    check("cubic P_v", expand(source).coeff(a, 3)
          - (S*F/r**3-F**2*W/r**4+I*e*Y*F/r**2))
    print("Field identities and cubic coefficients passed")


def check_jump():
    # (v+t)^(-k) after k-1 integrations by parts has coefficient 1/(k-1)!.
    u, h, j, e, x, d = symbols("IFpp cubicppp JFp e x d")
    density = u/math.factorial(2) - h/math.factorial(3) + I*e*j
    check("twice jump density", 2*density - (u-h/3+2*I*e*j))
    check("sign of Poisson kernel",
          1/(x+I*d)-1/(x-I*d)+2*I*d/(x**2+d**2))
    # Exact powers 0,...,N of the Richardson nodes. No floating point
    # approximation even when the individual weights are huge.
    require(N % 2 == 0, "kernel parity")
    nodes = range(1, N+1)
    v = [(-1)**(k-1)*math.comb(N, k) for k in nodes]
    sums = []
    for order in range(N+1):
        sums.append(sum(v))
        v = [k*w for k, w in zip(nodes, v)]
    require(sums[0] == 1 and not any(sums[1:N]), "Richardson cancellation")
    require(sums[N] == (-1)**(N-1)*math.factorial(N), "first surviving moment")
    # Polynomial division for the retained even normalized kernel moments.
    # For y^(2k) use quotient sum (-j²)^a*y^(2k-2-2a) and
    # remainder (-j²)^k. Verify coefficients after summing over j.
    for k in range(1, N//2):
        require(all(sums[2*a+1] == 0 for a in range(k)), "polynomial cancellation")
        require((-1)**k*sums[2*k] == 0, "even kernel moment")
    require(not any(sums[1:N:2]), "kernel decay to order N+2")
    print("Jump coefficients and all 1000 exact cancellation conditions passed")


def check_scales():
    # An exponent is the power of M in an upper bound. More is smaller.
    alpha, beta = Fr(1, 200), Fr(1, 20000)
    sigma, gamma = Fr(1, 100000), Fr(1, 16)
    a, r, psi = Fr("1.9"), Fr("1.88"), Fr("2.88")
    require(2-2*sigma > a and 2-3*alpha > a, "inner bootstrap")
    require(a-3*alpha >= r > alpha and 1+a-4*alpha >= psi > 1, "r and psi")
    require(2+a-4*alpha >= Fr("3.88"), "Q error")
    require(a-alpha >= Fr("1.89"), "f error")
    Xerr = min(1+a-4*alpha, 1+r-alpha, psi-alpha, 1+r-2*alpha)
    require(Xerr >= Fr("2.85"), "X error")
    # Use (6) and (9) here. The bootstrap bound a alone would lose too much.
    charge = min(2-2*sigma, Fr("3.88"))
    m_err = min(Fr("2.85")+1-alpha, r+2-2*alpha, 2*charge-2*alpha, 4-4*sigma)
    require(m_err >= Fr("3.8"), "mass error")
    cubic = min(2*a+1-4*alpha, 1+a+r-3*alpha, a+psi-3*alpha,
                1+a+r-4*alpha, Fr("3.8")+1-3*alpha)
    require(cubic >= Fr("4.7"), "cubic remainder")
    require(1-sigma > 10*beta and 1+a-4*alpha > 24*beta, "inner input")
    # Terms over d = v-b+eta. All exponents are powers of d here.
    require(min(16-2, 32-3)+1 >= 15, "exponent of p-1")
    require(min(16-3, 32-4, 16-2)+10+1 >= 24, "inner primitive")
    require(2*(10-1)-1 > 16 and 2*(10-1) > 16, "k,m improve")
    require(min(4-2, 8-3, 4+4-3, 8+4-4, 4+4-2) >= 0, "right integrands")
    require(4+1 < 6 < 7 and alpha > 7*beta, "complex disk containment")
    jump = [N*(alpha-7*beta), (N-1)*alpha-(N+2)*beta,
            N*alpha-(N+4)*beta]
    require(min(jump) > Fr("4.6") and min(jump+[cubic]) > Fr(7, 2), "jump errors")
    require(beta > sigma and 3*gamma < Fr(1, 2), "first hits and relative errors")
    require(2*(17**2+3**2) < 3*15*16, "slope inequality")
    gap = 2*(1+gamma)*(1-sigma)-(2+gamma)
    require(gap > 0, "terminal contradiction")
    print(f"Rational scales passed, smallest jump exponent {min(jump)}, final gap {gap}")


# The separate .lean source, if present, must agree with this copy.
LEAN_SOURCE = r"""import Mathlib.Analysis.Calculus.Deriv.MeanValue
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
"""


def check_lean():
    if "--python-only" in sys.argv:
        return
    source = BASE / "Coercivity.lean"
    if source.exists():
        require(source.read_text(encoding="utf-8") == LEAN_SOURCE, "Lean copy mismatch")
    tc_bin = Path.home() / ".elan/toolchains/leanprover--lean4---v4.35.0/bin"
    lean_default = tc_bin / "lean"
    lake_default = tc_bin / "lake"
    lean = os.environ.get("PC90160_LEAN") or os.environ.get("LEAN_BIN") or (
        str(lean_default) if lean_default.is_file() else shutil.which("lean")
    )
    lake_bin = str(lake_default) if lake_default.is_file() else shutil.which("lake")
    require(bool(lean), "missing installed Lean 4 binary; set LEAN_BIN or pass --python-only")
    pkg_env = os.environ.get("PC90160_PACKAGES") or os.environ.get("MATHLIB_PACKAGES")
    cache_env = os.environ.get("MATHLIB_CACHE")
    if pkg_env:
        packages = Path(pkg_env)
    elif cache_env:
        packages = Path(cache_env) / "packages"
    else:
        packages = BASE / ".lake/packages"
    env = os.environ.copy()
    if packages.is_dir():
        libs = [str(p) for p in sorted(packages.glob("*/.lake/build/lib/lean")) if p.is_dir()]
        if libs:
            prev = env.get("LEAN_PATH", "")
            env["LEAN_PATH"] = os.pathsep.join(libs + ([prev] if prev else []))
    env["TMPDIR"] = str(BASE)
    version = subprocess.check_output([lean, "--version"], text=True, env=env)
    require("version 4." in version, version)
    names = [
        "polar_components", "rotation", "remove_correction",
        "record_bounds", "record_slope", "ratio_antitone",
        "endpoint_comparison", "first_hit_records", "comparison_from_records",
    ]
    audit = "".join(f"\n#print axioms PC90160.{name}\n" for name in names)
    if env.get("LEAN_PATH"):
        result = subprocess.run([lean, "-j1", "--stdin"], text=True, env=env,
                                input=LEAN_SOURCE + audit, cwd=BASE,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    elif lake_bin and (BASE / "lakefile.toml").is_file():
        result = subprocess.run([lake_bin, "env", lean, "-j1", "--stdin"], text=True, env=env,
                                input=LEAN_SOURCE + audit, cwd=BASE,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    else:
        result = subprocess.run([lean, "-j1", "--stdin"], text=True, env=env,
                                input=LEAN_SOURCE + audit, cwd=BASE,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    require(result.returncode == 0, result.stdout)
    require("warning:" not in result.stdout and "sorryAx" not in result.stdout, result.stdout)
    require(len(result.stdout.strip().splitlines()) == len(names), result.stdout)
    for name in names:
        report = f"'PC90160.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]"
        require(report in result.stdout, result.stdout)
    print("Lean 4.35.0 polar identities, record propagation and comparison passed (9/9 standard-axiom theorems)")
    print(result.stdout.strip())


if __name__ == "__main__":
    check_fields()
    check_jump()
    check_scales()
    check_lean()
    print("ALL VERIFICATION CHECKS PASSED")

