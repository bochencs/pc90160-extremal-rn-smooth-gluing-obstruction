# Obstruction to All-Orders Smooth Characteristic Gluing of a Minkowski Light Cone to an Extremal Reissner–Nordström Horizon

**PC-90160 · General relativity & partial differential equations**

For the four-dimensional spherically symmetric Einstein–Maxwell–charged-massless-scalar characteristic system of Kehle and Unger ([arXiv:2211.15742v2](https://arxiv.org/abs/2211.15742v2), *J. Eur. Math. Soc.* 2025, Remarks 1.6 and 1.8), **no finite dimensionless coupling $e > 0$ admits a single smooth trace $\phi \in C^\infty([0, 1]; \mathbb{C})$** (with all derivatives vanishing at $V = 0$ and $V = 1$, $r(1) = 1$, $r'(1) = 0$, $Q(0) = 0$, $Q(1) = 1$, $r'(0) > 0$, and $r, D > 0$ on $[0, 1]$) satisfying

$$\partial_U^j \Phi(0, 1) = 0 \qquad \text{for every } j \ge 1.$$

Equivalently, for every finite $e > 0$ and every admissible smooth trace $\phi$, at least one finite-order transverse derivative $\partial_U^j \Phi(0, 1)$ is nonzero at the terminal horizon sphere.

## Proof Architecture

[PROOF.md](PROOF.md) gives the self-contained negative proof:

1. **Transverse Banach-space analyticity in $U$ (§1):** Because the spherically symmetric characteristic recursion involves no second $V$-derivatives of $(r, r_V, \Phi, \Phi_V, L)$, it forms a locally holomorphic ODE in $U$ on a Banach neighborhood of $U = 0$ even for non-analytic $C^\infty$ data in $V$ (as also noted in the proposers' preparation note [`extremal/smooth.md`](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/5bd1c24bf74e7a546533238052642509e1f9c3db/extremal/smooth.md)). Vanishing of $\partial_U^j \Phi(0, 1)$ for all $j \ge 1$ together with $\phi(1) = 0$ forces the terminal scalar field to vanish identically on a positive-radius complex $U$-disk, equating the flat-end and horizon-end gauge primitives along every regular continuation.
2. **Extremal endpoint invariant, complex-time continuation, and Hawking-mass cubic kernel (§§2–3):** On the terminal sphere $v = \ell$, $\psi(t, \ell) \equiv 0$ yields the exact extremal Raychaudhuri/mass invariant $q(t, \ell) = k(t, \ell)(1 - 1/r(t, \ell))^2$, controlling outer real continuation and gluing holomorphic disks across the evaluation interval in complexified transverse time $t$ (while keeping $V$ strictly real). Near the pulse onset $V_* < 1$, expanding the flat-end primitive via $Q = J + O(M^{3.88}) = O(M^{2 - 2\sigma})$ produces the uniform cubic integral approximation (12) carrying the negative fourth-power Hawking-mass boundary kernel $-|F|^2 F / (t + v)^4$ up to $O(M^{4.7})$.
3. **Order-1000 forward-difference jump and first-hit record contradiction (§§4–5):** Applying an $N = 1000$ forward-difference kernel across the upper and lower complex-time evaluations extracts the local jump density (15). Between the first hitting times $a_0 < a_1$ of $R = |F|$ at levels $M^{17/16}$ and $M/2$, polar decomposition shows that every intermediate point is a strict record ($R' > 0$) and that $I^2 / R^3$ (where $I(v) = \int_0^v |F'|^2$) is strictly non-increasing without any phase-regularity or single-bump assumption, whereas flatness at $V_*$ forces the opposite endpoint bound $1/2 \le C M^{49983/800000} \to 0$ as $b \downarrow 0$.

## Offline Verification

Exact symbolic field/mass identities (SymPy), all 1,000 integer moment-cancellation conditions, exact rational scale-exponent inequalities, nine formal theorems in [Coercivity.lean](Coercivity.lean) (Lean 4.35.0 with Mathlib `v4.35.0`), and Chebyshev–Lobatto $U$-series / complex-contour diagnostics:

```sh
python3 -B verify_pc90160.py
python3 -B useries_crosscheck.py
shasum -a 256 -c SHA256SUMS.txt
```

If Mathlib `.olean` artifacts are not pre-populated in `MATHLIB_PACKAGES` or `MATHLIB_CACHE`, run `lake exe cache get && lake build` first (or pass `--python-only` to `verify_pc90160.py`).
