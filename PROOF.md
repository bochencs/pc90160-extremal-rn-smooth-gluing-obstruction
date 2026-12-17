# An obstruction to matching all transverse orders on a charged null cone

## Statement and method

**Theorem (PC-90160).** There is no trace in the question, for any fixed finite $e>0$.

Precisely, let $\phi$ be complex, smooth on $[0,1]$, flat at both endpoints (including its values). Take
$$
 r''=-r|\phi'|^2,\qquad Q'=er^2\operatorname{Im}(\phi\overline{\phi'}),\qquad
 D'=1-Q^2/r^2
$$
with $r(1)=Q(1)=1,\ r'(1)=Q(0)=0,\ r'(0)>0,\ D(0)=r(0)/r'(0)$, and with $r,D>0$. For the transverse recursion (1), at least one $\partial_U^j\Phi(0,1)$, $j\ge1$, is nonzero.

The argument uses analyticity in the transverse variable only. An infinite jet of zeros at the last sphere gives a second way of computing the transverse vector field, integrating the scalar equation from the far end. The second field is regular on a complex neighborhood where the first field encounters small denominators. At the beginning of the scalar pulse the first nonlinear term is a Cauchy integral of degree three in the data. Comparing the two continuations makes its jump too small. A differential inequality at successive maxima of the scalar then contradicts flatness. All scales below are chosen **after** fixing a putative single trace. There is no uniform claim about families of traces.

## 1. Converting the recursion to two analytic vector fields

Write $E=\exp L$, $a=-1/(4r'(0))$. The recursion of the question is the Taylor recursion for the following system, with $(r,\Phi,L)|_{U=0}=(r,\phi,0)$ and all integrals taken from $0$ to $V$.
$$
\begin{aligned}
 Q&=e\int r^2\operatorname{Im}(\Phi\overline{\Phi_V}),\quad
 A_{\rm old}=-\int E Q/(2r^2),\\
 r_U&=\big[a r(U,0)+\tfrac14\int E(-1+Q^2/r^2)\big]/r,\\
 B&=-\big[\int(r_U\Phi_V+ieE Q\Phi/(4r))\big]/r,\quad
 \Phi_U=B-ie A_{\rm old}\Phi,\\
 L_U&=\int[2r_U r_V/r^2+E(1-2Q^2/r^2)/(2r^2)-2\operatorname{Re}(B\overline{\Phi_V})].
\end{aligned}                                                    \tag{1}
$$
This is an analytic ODE on the real Banach space of $C^2$ profiles with $r>0$. Differentiation loses one derivative, recovered by the primitive, and products, evaluations, the exponential and reciprocals have convergent local power series. Throughout, complexification treats the real and imaginary components as separate complex variables. Equivalently one evolves a field and its formal conjugate independently, using the conjugated formula for the second. A squared modulus becomes their product. Bounds on a complexified scalar always include its formal conjugate.

Here are the ODE facts we use. In a complex Banach ball of radius $h$ about initial data, with a holomorphic vector field bounded by $K$, the derivative on the half ball has norm at most $2K/h$ by the one-variable Cauchy formula along lines. On a time disk of radius $h/(8(K+1))$, integration along radii of the disk maps holomorphic functions within $h/2$ of the initial value into the same ball and contracts their supremum distance by at least a factor of four. Iteration converges uniformly to the unique solution there. Local uniqueness also follows by subdividing any short path into contraction intervals. This proves real analyticity by restriction, and permits continuation along finite paths whenever a common such ball and bound are available. The identity principle along a chain of these disks follows by uniqueness of convergent Taylor series, applied to scalar evaluations.

Assume henceforth that all required jets vanish. The local analytic solution of (1) has exactly the prescribed Taylor recursion, so $\Phi(U,1)=0$ for $U$ in an interval. The same holds for the formal conjugate. No hypothesis about convergence of an arbitrary formal jet is needed.

### Coordinates at the start of the pulse

Let $V_*$ be the infimum of the nonzero set of $\phi$, which is nonempty by $Q(1)=1$. Up to $V_*$ the solution is flat space, with $r=r(0,0)+aU+r'(0)V,\ L=Q=\Phi=A_{\rm old}=0$, by direct substitution and uniqueness on that restricted interval. In particular $T=r(0,V_*)>0$ and $r_V(0,V_*)=r'(0)>0$. On the rest of the segment use a smooth increasing coordinate $v$ with positive derivative, $v=0$ at $V_*$, equal to $r(0,V)-T$ near $V_*$. Extend it by continuing its positive derivative smoothly to a positive constant. Denote its last value by $\ell$. Set
$$
 F(v)=r(0,V(v))\phi(V(v)).
$$
It is flat at zero and nonzero somewhere in every $[0,b]$, $b>0$.

Fix small $b>0$ and take $t=r(U,V(b))-b$, initially $T$. Its original $U$ derivative is strictly negative at the initial cone since $r_U=-D/(4r)$ there. Thus this is a local analytic change of parameter. Write $A_0=U_t A_{\rm old}$ in these coordinates. With $\lambda(t)=-\int_T^t A_0(\tau,b)\,d\tau$, set $A=A_0+\partial_t\lambda$ and replace the scalar by $e^{-ie\lambda}\Phi$, still denoted by $\Phi$. Thus $A(t,b)=0$ and the initial scalar is unchanged. Define
$$
 G=-E U_t V_v/4,\quad p=r_t,\quad q=r_v,\quad k=G/p,\quad
 m=\tfrac r2(1-pq/G),\qquad f=1-2m/r.
$$
Initially $G,p,k>0$, $p(t,b)=1,\ q=k f$. Write $D_t=\partial_t+ieA$, $\psi=r\Phi,\ P=D_t\psi,\ X=P-p\psi/r$. We use $m$ for the Hawking mass throughout. The scalar field is massless.

### Identities including the propagated constraints

With $\chi=D_t\Phi,\ h=\Phi_v,\ g=\log G,\ S=p_v=q_t$, taking $V$ derivatives in (1) and changing variables gives
$$
\begin{aligned}
 S&=(G-pq)/r-GQ^2/r^3,\quad
 g_{tv}=2pq/r^2-2G(1-2Q^2/r^2)/r^2-2\operatorname{Re}(\chi\bar h),\\
 A_v&=2GQ/r^2,\qquad Q_v=e r^2\operatorname{Im}(\Phi\bar h),\\
 \chi_v&=-(p h+q\chi)/r+ieGQ\Phi/r^2,\qquad
 D_t h=-(p h+q\chi)/r-ieGQ\Phi/r^2 .
\end{aligned}                                                        \tag{2}
$$
For instance the two scalar equations differ by $ieA_v\Phi$. The gauge terms cancel in derivatives of charge-neutral products. Adding $\partial_t Q_v$ to $\partial_v(e r^2\operatorname{Im}(\Phi\bar\chi))$ gives zero since $\chi\bar h+h\bar\chi$ is real and the two terms from differentiating $r^2$ cancel the common part of the wave equations. The zero boundary data at $v=0$ give $Q_t=-e r^2\operatorname{Im}(\Phi\bar\chi)$.

For clarity put $C=p_t-p g_t+r|\chi|^2$. Differentiating the first equation of (2) gives
$$
 S_t-g_t S=-q(p_t-pg_t)/r-2pS/r+2pGQ^2/r^4-2GQ Q_t/r^3 .
$$
In $C_v=S_t-g_tS-pg_{tv}+q|\chi|^2+2r\operatorname{Re}(\chi_v\bar\chi)$ the last charge term cancels the imaginary-potential contribution. Substitution gives $C_v=-q C/r$. At $v=0$, $p=aU_t$, $G=-U_t V_v/4$, $V_v=1/r'(0)$ and $\chi=0$. Thus $p/G=1$ there and $C=0$ first there and then everywhere. Exchanging $t,p,\chi$ with $v,q,h$ in the same calculation, using $D_t h$ and $Q_v$ with both signs reversed from their partners, gives
$$
 (q_v-qg_v+r|h|^2)_t=-(p/r)(q_v-qg_v+r|h|^2).
$$
Its initial value vanishes by $r''=-r|\phi'|^2$ and the coordinate change. Thus $(q/G)_v=-r|h|^2/G$. Differentiating $m$ and replacing $S,p_t-pg_t,q_v-qg_v$ now yields
$$
 m_v=\frac{r^2|h|^2}{2k}+\frac{qQ^2}{2r^2},\qquad
 m_t=\frac{f|X|^2}{2p}+\frac{pQ^2}{2r^2}.                       \tag{3}
$$
Indeed in $2m_t$ the terms $2mp/r$ and $-rpS/G$ sum to $pQ^2/r^2$, and $-rq(p_t-pg_t)/G=f|X|^2/p$. The $v$ computation interchanges the two directions.

### The two ODEs

For the state $Y=(r,\psi,k,m,Q)$ compute
$$
\begin{aligned}
 p&=\exp\int_b^v k(2m/r^2-Q^2/r^3),\qquad
 A=\int_b^v 2pkQ/r^2,\\
 W&=pk(2m/r^3-Q^2/r^4+ieQ/r^2)\psi,\qquad
 P=\int_0^v W \quad\text{or}\quad P=\int_\ell^v W,\\
 r_t&=p,\quad \psi_t=P-ieA\psi,\quad k_t=k|X|^2/(p r),\\
 m_t&=f|X|^2/(2p)+pQ^2/(2r^2),\qquad
 Q_t=-e\operatorname{Im}(\psi\bar P).
\end{aligned}                                                       \tag{4}
$$
Indeed $p_v=S=pk(2m/r^2-Q^2/r^3)$ with $p(t,b)=1$, $P_v=S\Phi+ieGQ\Phi/r=W$, $P(t,0)=0$, and $C=0$ gives the formula for $k_t$. The second choice of primitive is valid because $\psi(t,\ell)=0$ identically and hence $P(t,\ell)=0$. Call the first ODE the left equation, the second on $[b,\ell]$ the right equation. Both act on continuous profiles, using no $v$ derivatives. Every continuation of the left germ along a path with regular coefficients still satisfies $P(t,\ell)=\psi(t,\ell)=0$ by analyticity. Thus its restriction is a continuation of the right germ along that path, with the same $t$ and the same gauge.

On real intervals the smooth differential identities above persist. To see this explicitly, (4) is analytic also on $C^1$ profiles, and a $C^0$ solution on a compact regular path starting with $C^1$ data remains $C^1$. In fact $p_v,A_v,P_v$ only involve the undifferentiated profiles, and differentiation of the remaining right sides gives a bound $C(1+\|Y_v\|_\infty)$ wherever the profiles, reciprocals of $r,p$, and $p$ are bounded. Integration gives a finite bound by the scalar exponential estimate, proving continuation in $C^1$. Consequently $q=k f$, (3), $Q_v$, and the endpoint identities persist by analytic identity, with $G=pk$. For Raychaudhuri we use $q/G=(q/G)(t,0)-\int_0^v r|h|^2/G$ to avoid second derivatives. Likewise $m(t,0)=Q(t,0)=\psi(t,0)=0$ persists from the flat portion. This justifies their use beyond the initial coordinate patch.

## 2. Quantitative continuation near the beginning of the pulse

Write
$$
 M=\max_{[0,b]}|F|,\qquad
 \sigma=1/100000,\quad \delta=M^{1/200},\quad \eta=M^{1/20000},
 \quad N=1000 .
$$
Here $0<M\to0$ as $b\downarrow0$, and every positive power of $M$ is smaller than every fixed positive power of $b$ for sufficiently small $b$, by flatness. Constants below may depend on the fixed profiles, $T,e,\ell$, and fixed exponents, never on $b$ or the evaluation point. A small fixed $c>0$ will be chosen inside the coordinate neighborhood where $r(T,v)=T+v$, then $b<c$ sufficiently small. Estimates away from zero can also depend on $c$.

We give the details because a radius depending arbitrarily on the small minimum of $r$ would not suffice.

### Flatness and initial estimates

For any fixed integer $j\ge1$ and $0<\epsilon<1$, on any initial interval with maximum $M_0>0$ sufficiently small,
$$
 \sup |F^{(j)}|\le C_{j,\epsilon} M_0^{1-\epsilon}.               \tag{5}
$$
Extend $F$ by zero to negative arguments. Taylor expand at each point using the $n$ samples at backward offsets $0,h,\ldots,(n-1)h$, $n>j/\epsilon$, $h=M_0^{1/n}$. The degree $n-1$ Taylor coefficients scaled by the corresponding powers of $h$ are bounded by $C_n(M_0+h^n\sup|F^{(n)}|)$, by the inverse of the fixed Vandermonde matrix at distinct nodes $0,-1,\ldots,-(n-1)$. Division by $h^j$ proves (5). In particular with $d=v-b+\eta$ on $[b,c]$,
$$
 |F(v)|+|F'(v)|\le C_0 d^{10}.
$$
Indeed Taylor expansion of each through degree nine at $b$ bounds the polynomial by $O(M^{1-\sigma})$ using (5), and the remainder by $O((v-b)^{10})$. The former is $o(\eta^{10})$. Increase $C_0$ to be at least 1.

Define
$$
 I(v)=\int_0^v |F'|^2,\qquad J(v)=e\int_0^v \operatorname{Im}(F\overline{F'}).
$$
Initially $Q=J$, $k(T,0)=1$, $m(T,0)=0$. On $[0,c]$, $q(T,v)=1$ gives $1/k=f$. The initial functions $k$ and $m$ are independent of $b$, since $G/p=-E V_v/(4r_U)$. By (3), using bounded initial $1/k$, $r\ge T$, and the bounds just obtained,
$$
 |m|+|Q|+|k-1|=
 \begin{cases}
 O(M^{2-2\sigma}) & (0\le v\le b),\\
 O(d^{20}) & (b\le v\le c)
 \end{cases}                                                     \tag{6}
$$
at $t=T$. Here $Q$ is estimated first, then $m$, then $k-1=2km/r$. More precisely, on $[0,b]$,
$$
 m(T,v)=\tfrac12\left(I(v)-\frac{|F(v)|^2}{T+v}\right)+O(M^{4-4\sigma}).     \tag{7}
$$
This follows by replacing $1/k$ by 1 in (3), dropping the term quadratic in $Q$, and using
$\left|F'-F/(T+v)\right|^2=|F'|^2-(|F|^2/(T+v))'$.

### Paths and estimates on the inner segment

Use the left equation along the real path from $T$ down to $b$, then vertically to $b\pm i N\delta$. Use also the horizontal paths from $b\pm i y$ to $-b+\eta\pm i y$ for $\delta\le y\le N\delta$, each reached by the indicated vertical path. Lengths are bounded by $T+2$ for small $b$. On $[0,b]$, $w=t+v$ has modulus at least $\delta$, and on $[b,c]$ its real part is at least $d$.

We first solve just on $[0,c]$, which is closed for the left equation. All the estimates below hold up to any earlier point on each path. On $[0,b]$ suppose
$$
 |r-w|\le\delta/2,\quad |\psi|\le2M,\qquad
 |m|+|Q|+|k-1|\le M^{1.9}.                                      \tag{8}
$$
These bounds hold strictly at the start. The two integrals based at $b$ and the one based at zero give
$$
 p-1=O(M^{1.9}\delta^{-3}),\qquad
 A=O(M^{1.9}\delta^{-2}),\qquad P=O(M^{2.9}\delta^{-4}).
$$
In particular $p,1/p,f$ are bounded. Thus $X=O(M/\delta)$ and
$$
 |k_t|+|m_t|=O(M^2\delta^{-3}),\quad |Q_t|=O(M^{3.9}\delta^{-4}).
$$
Integration improves (8) strictly for small $b$, and gives
$$
 r-w=O(M^{1.88}),\quad \psi-F=O(M^{2.88}),\quad Q-J=O(M^{3.88}).
                                                                    \tag{9}
$$
The powers used here and below are rational (for example $1.88=47/25$). All bounds hold for both scalar components in the complexification.

On $[b,c]$ suppose simultaneously
$$
 |r-w|\le d/2,\quad |\psi|\le 2C_0 d^{10},\qquad
 |m|+|Q|+|k-1|\le d^{16}.                                        \tag{10}
$$
Every integral from $b$ to $v$ uses $d'\le d$ with $d'=v'-b+\eta$. The integrands for $\log p,A$ are $O((d')^{14})$, so $p-1,A=O(d^{15})$. The integrand $W$ is $O((d')^{23})$. The input $P(t,b)=O(M^{2.9}\delta^{-4})=o(\eta^{24})$ gives $P=O(d^{24})$. Thus $X=O(d^9)$, and
$$
 k_t=O(d^{17}),\quad m_t=O(d^{18}),\quad Q_t=O(d^{34}),\quad
 \psi_t=O(d^{24}),\quad (r-w)_t=O(d^{15}).
$$
All constants here can be taken independent of $c$ within a fixed small coordinate neighborhood. Since $d\le c$ for small $b$, (6) and integration improve (10) strictly after fixing $c$ small. The continuity argument for (8),(10) is now complete. For each fixed $b$ the lower bounds on $|r|$ are positive and the states bounded, so the ODE ball criterion precludes any earlier failure of continuation. In particular at $v=c$, $|r|\ge c/4$ for $b<c/2$, and $p,1/p,A,P$ are uniformly bounded there.

### The rest of the interval

During real continuation from $T$ to $b$, $k>0,\ p>0$ while the solution is regular, by (4) and its exponential form for $p$. Also $k\le k(T,\cdot)$ because $t$ decreases. At $v=\ell$, $Q=1$ and $m+1/(2r)=1$ by (4), the initial $q=0,r=1$, and $P=\psi=0$. Hence
$$
 q(t,\ell)=k(t,\ell)(1-1/r(t,\ell))^2\ge0.
$$
The integrated Raychaudhuri identity implies $q\ge0$ everywhere. It follows that $1\ge r\ge r(t,c)\ge c/4$ on $[c,\ell]$. By (3) and $m(t,0)=0$ we have $0\le m\le r/2$ and $\int_c^\ell r^2|\Phi_v|^2/(2k)\le 1/2$. This bounds $\Phi$ by integration from $c$ and Cauchy–Schwarz, and bounds $Q$ by its $v$ equation. All constants are uniform in small $b$. Consequently the integrals in (4) bound $p,1/p,A,P$ on this segment using their values at $c$, and $k_t/k$ is bounded. These estimates and the inner bounds guarantee continuation to $t=b$, by the same ODE criterion. All inequalities were used only on real regular subintervals, so the argument also rules out a first breakdown of positivity before $b$.

On the subsequent complex paths the length from $b$ is $O(b)$. As long as the outer state stays in a fixed sufficiently small supremum ball around its value at $b$, $|r|\ge c/8$ there. The inner bounds at $c$ and the formulas for $p,A,P$ then bound the outer vector field by a constant depending on $c$ alone and the fixed data. Integration over $O(b)$ keeps it strictly in that ball. Thus we have the full left solution on the paths, with the terminal identities still true, and uniform bounds on $Y,p,1/p,A,P$ on $[b,\ell]$. On this interval $|r|\ge\eta/2$ for small $b$.

## 3. Holomorphic continuation of the transverse derivative and its cubic term

### Crossing the real axis using the terminal condition

For each $x\in[-b+\eta,b]$ take the left solution at $t=x+i\delta$ and restrict to $[b,\ell]$. In a supremum ball of radius $\eta^4$ about that state the **right** equation has vector field bounded by $C/\eta$. In fact on $[b,c]$ one has $|r|\ge d/3,\ |k|\le 3,\ |m|+|Q|+|\psi|\le C d^4$ throughout that ball by (10). On $[c,\ell]$ all profiles are bounded and $|r|\ge c/16$. The integrand for the exponent of $p$ is therefore bounded in absolute value, so both $p$ and $1/p$ are bounded. The same reasoning bounds $A,W$ and the right primitive $P$ uniformly. In particular $X$ is bounded, and the only remaining loss is at most $C/\eta$ in the formula for $k_t$.

By the ODE estimate in §1 we can use disks of radius $\eta^6$ for all these centers when $b$ is small enough. They define one solution in their union. Indeed each disk agrees along the part of the upper horizontal line inside it with the restricted left continuation, by uniqueness of the right ODE along that line. If two such disks intersect, their midpoint is on this same line inside both, so they agree on the intersection. The union contains $b$, the vertical segments from $b$, and all the horizontal paths of §2 since $(N+1)\delta=o(\eta^6)$. Agreement at $b$ follows first by reversing the short vertical segment from $b+i\delta$. Uniqueness for the right equation along every other path then identifies all the restrictions with this single solution. In particular
$$
 Z(t)=P(t,b)\quad\text{computed by the right primitive}
$$
is holomorphic, uniformly bounded on the disks $|t-x|<\eta^7$, $-b+\eta\le x\le b$, and on both families of paths equals $P(t,b)$ computed from zero. The agreement uses no continuation of the left equation through a zero of $r$.

### Cubic formula along the paths

On $[0,b]$ let $w=t+v$ as before. From (8),(9),
$$
 X=-F/w+O(M^{2.85}),\quad p-1=O(M^{1.88}),\quad f-1=O(M^{1.89}).
$$
For the first estimate use $|1/r-1/w|\le 2|r-w|\delta^{-2}$, $|F|\le M$, and the bound on $P$. In the mass equation we use (6) and (9) together to obtain $Q=J+O(M^{3.88})=O(M^{2-2\sigma})$. Hence $pQ^2/(2r^2)=O(M^{4-4\sigma}\delta^{-2})$. The error in the product $X\overline X$ is $O(M^{2.85} M/\delta)$, and replacing $f/p$ by 1 costs $O(M^{1.88}M^2\delta^{-2})$. Thus
$$
 m_t=|F|^2/(2w^2)+O(M^{3.8}),\qquad
 m=\tfrac12(I-|F|^2/w)+O(M^{3.8}) .                             \tag{11}
$$
Here the formal conjugate of the leading $-F/w$ is $-\overline F/w$ at the same complex time. The second equality follows by integration along the specified path from (7). Substitution in $W$ gives on both horizontal paths
$$
 Z(t)=K(t)+O(M^{4.7}),\qquad
 K(t)=\int_0^b\left[
 \frac{IF}{(t+v)^3}-\frac{|F|^2 F}{(t+v)^4}
        +ie\frac{JF}{(t+v)^2}\right]\,dv .                        \tag{12}
$$
For an explicit error check, $|m|,|Q|\le M^{1.9}$, $pk-1=O(M^{1.88})$, and $|\psi|\le2M$. Dropping $Q^2$ costs $O(M^{4.8}\delta^{-4})$. In the remaining terms replacement of $pk,\psi$ costs $O(M^{4.78}\delta^{-3})$, changing $r^{-j}$ to $w^{-j}$ for $j\le3$ costs $O(M^{4.78}\delta^{-4})$ by the difference of powers, and replacing $m,Q$ using (11),(9) costs $O(M^{4.8}\delta^{-3})$. All are $O(M^{4.7})$. In particular the negative quartic-denominator term in (12) is essential.

## 4. Extracting the jump with a uniform error

Set $c_j=(-1)^{j-1}\binom Nj$ for $1\le j\le N$. Then
$\sum c_j=1,\ \sum c_j j^k=0$ for $1\le k<N$, by applying the $N$th forward difference to polynomials of degree $<N$ (each difference reduces degree). For $0\le s\le b-\eta$ define
$$
 \mathcal D_s Z=\sum_{j=1}^N c_j\big[Z(-s+ij\delta)-Z(-s-ij\delta)\big].
$$
Taylor expansion on a circle of radius $\eta^7/2$ about $-s$ gives $\mathcal D_s Z=O((\delta/\eta^7)^N)$ by Cauchy bounds and cancellation through degree $N-1$. The constants can depend on $N$, which is fixed. Hence
$$
 |\mathcal D_s K|\le C\big[M^{4.7}+(\delta/\eta^7)^N\big].        \tag{13}
$$

We next compute the same expression from the integrands. Define
$$
 H=I F-\tfrac13(|F|^2F)' +2ie\int_0^v J F .
$$
We claim, uniformly over the indicated $s$,
$$
 \mathcal D_s K=-\pi i H''(s)
   +O\left(\delta^{N-1}\eta^{-(N+2)}+\delta^N\eta^{-(N+4)}\right). \tag{14}
$$

To prove this, extend the numerators by zero on the left of zero. They are smooth there. Multiply each by a smooth cutoff $\xi$ equal to 1 up to $b-\eta/2$, zero from $b-\eta/4$ onwards, with derivatives of order $k$ bounded by $C_k\eta^{-k}$. One can rescale a transition formed from $u(x)=e^{-1/x}$ for $x>0$, $u=0$ otherwise, using $u(1-x)/(u(x)+u(1-x))$. For the discarded part $v-s\ge\eta/2$. Each kernel of order $j_0\le4$ there is bounded by $C\eta^{-4}$ on the time circle of radius $\eta/4$ about $-s$. The same Taylor cancellation bounds its contribution by $O(\delta^N\eta^{-(N+4)})$, since the numerators are bounded.

Integrating by parts for the retained terms replaces the integral by
$$
 \int_{\mathbb R}\frac{g(v)}{t+v}\,dv,\qquad
 g=\tfrac12(\xi IF)''-\tfrac16(\xi |F|^2 F)'''+ie(\xi JF)' .
$$
There are no boundary terms. Thus $g(s)=H''(s)/2$ and $\|g^{(N-1)}\|_\infty\le C\eta^{-(N+2)}$, using only finitely many bounded derivatives of the fixed data.

For completeness the difference of this Cauchy integral is exactly
$$
 -2\pi i\int_{\mathbb R} g(s+\delta y)L_N(y)\,dy,\qquad
 L_N(y)=\frac1\pi\sum_{j=1}^N\frac{c_j j}{y^2+j^2}.
$$
Its kernel integrates to 1 and is $O_N((1+|y|)^{-N-2})$ since $N$ is even and expansion at infinity cancels $j,j^3,\ldots,j^{N-1}$. Its moments of degrees 1 through $N-2$ vanish. For odd degrees this follows by symmetry. For degree $2k$ divide $y^{2k}$ by $y^2+j^2$. All polynomial terms cancel in the sum by the odd power identities, leaving remainder $(-j^2)^k/(y^2+j^2)$ in each quotient expansion. The moment is $(-1)^k\sum c_j j^{2k}=0$. The absolute moment of order $N-1$ is finite. Taylor's formula for $g$ through order $N-2$ therefore proves (14), including at $s=0$.

Since $N(1/200-7/20000)=4.65$, and the two error exponents in (14) exceed $4.6$, (13),(14) give in particular $\|H''\|_{[0,b-\eta]}\le C M^{7/2}$. Flatness gives $H(0)=H'(0)=0$. Integrating twice proves
$$
 \left| I F-\tfrac13(|F|^2F)' +2ie\int_0^s J(v)F(v)\,dv \right|
 \le C M^{7/2}\qquad(0\le s\le b-\eta),                         \tag{15}
$$
where pointwise terms are evaluated at $s$.

## 5. A flat nonzero pulse cannot satisfy (15)

Write $R=|F|$ and call $s$ a record if $R(s)=\max_{0\le v\le s}R(v)$, allowing ties. By (5) the maximum on $[0,b-\eta]$ is at least $M-C\eta M^{1-\sigma}>M/2$ for small $b$, since $1/20000>\sigma$. Take $\gamma=1/16$. Let $a_0,a_1$ be the first times $R$ reaches $M^{1+\gamma}$ and $M/2$ respectively. They exist and $0<a_0<a_1\le b-\eta$.

At a record $s$ in this interval, $I(s)\ge R(s)^2/s$ by Cauchy–Schwarz. For $v\le s$ we have $|J(v)|\le e v I(v)$, by bounding $|F(u)|\le\sqrt{v I(v)}$ on $[0,v]$ and integrating $|F'|$. Consequently
$$
 \left|2ie\int_0^s J F\right|\le 2e^2 b^2 I(s)R(s),\qquad
 \frac{CM^{7/2}}{I(s)R(s)}\le C b M^{1/2-3\gamma}.
$$
Both relative errors tend to zero at every fixed finite coupling. At all such records, for small enough $b$, (15) yields
$$
 \left|I F-\tfrac13(R^2F)'\right|\le I R/16.                    \tag{16}
$$

Rotate $F,F'$ by $\overline F/R$ at a point of positive $R$, obtaining $R,d_0+i w_0$ with $d_0=R'$ and $I'=d_0^2+w_0^2$. The rotated real and imaginary parts on the left of (16) before taking the norm are $R(I-Rd_0)$ and $-R^2 w_0/3$. Thus
$$
 15I/16\le R d_0\le 17I/16,\qquad |R w_0|\le 3I/16.
$$
In particular $R'>0$ at every record in the interval. If a point of $[a_0,a_1]$ failed to be a record, a maximum up to that point would be attained earlier, at an interior record at or after $a_0$, with derivative zero. The strict inequality rules this out, so every point of $[a_0,a_1]$ is a record.

On the whole interval,
$$
 2R^2 I'\le 2(17^2+3^2)I^2/16^2 < 3(15/16) I^2\le 3I R R'.
$$
Hence $I^2/R^3$ is nonincreasing by differentiation. Since $a_1\le b<1$, $I(a_1)\ge R(a_1)^2$. Combining the endpoint bounds gives
$$
 R(a_1)\le I(a_1)^2/R(a_1)^3\le I(a_0)^2/R(a_0)^3
       \le 4R'(a_0)^2/R(a_0).
$$
But (5) on the prefix ending at $a_0$ yields
$$
 \tfrac12 M^{2+\gamma}=R(a_0)R(a_1)
 \le 4|F'(a_0)|^2\le C M^{2(1+\gamma)(1-\sigma)}.
$$
This is impossible as $b\downarrow0$ because $2(1+\gamma)(1-\sigma)>2+\gamma$. The contradiction proves the theorem. $\square$

The proof applies also when there are infinitely many components of the nonzero set accumulating at its left endpoint. No bound on phase derivatives at zeros, no positive lower bound on the support length, and no analytic or Gevrey assumption in $v$ entered the proof. In particular a sequence of corrections producing one admissible smooth trace at fixed coupling would still be subject to (15). The conclusion does not imply that the infimum of the couplings for finite-order gluing tends to infinity.

## 6. Relation to prior work and references

The double-null field equations and the finite-order characteristic gluing problem originate in [1]; the problem proposers' preparation note [5] observes the $C^1$ transverse $U$-analyticity reduction of the infinite terminal jet to $\Phi(U, 1) \equiv 0$. Combining that terminal identity along the continued solution with the complex-time continuation comparison (§§2–3), the negative fourth-power Hawking-mass kernel in (12), and the uniform finite-scale jump and first-hit record-ratio contradiction (§§4–5) excludes any simultaneous all-orders smooth trace at fixed finite $e > 0$.

1. C. Kehle and R. Unger, *Gravitational collapse to extremal black holes and the third law of black hole thermodynamics*, [arXiv:2211.15742v2](https://arxiv.org/abs/2211.15742v2), *J. Eur. Math. Soc.* (online 2025), [DOI 10.4171/JEMS/1591](https://doi.org/10.4171/JEMS/1591), Remarks 1.6 and 1.8, Eqs. (2.4)–(2.14) and Theorem 2B.
2. B. Schneider, *Scalar charge bounds for extremal black hole formation*, [arXiv:2608.23355v1](https://arxiv.org/abs/2608.23355v1), Theorem A.
3. J. Lee, *Flexible numerical characteristic gluing to extremal Reissner–Nordström black holes*, [arXiv:2609.22518v1](https://arxiv.org/abs/2609.22518v1), §2.2, Appendix A, Table 1 and Note Added.
4. S. Hod and T. Piran, *The third law of black hole thermodynamics and the mass-to-charge ratio of scalar fields*, [arXiv:2609.30170v1](https://arxiv.org/abs/2609.30170v1); see also [arXiv:2609.16127](https://arxiv.org/abs/2609.16127).
5. X. Zhang and Z. Cui, problem preparation notes for [Physics Commons #1882](https://github.com/OpenRSI-Foundation/physics-commons/issues/1882) ([`extremal/smooth.md`](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/5bd1c24bf74e7a546533238052642509e1f9c3db/extremal/smooth.md) and [`extremal/threshold.md`](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/5bd1c24bf74e7a546533238052642509e1f9c3db/extremal/threshold.md)).
6. Related characteristic gluing, collapse, and scalar-tail results: B. Gadioux, H. S. Reall and J. E. Santos, [arXiv:2512.10008](https://arxiv.org/abs/2512.10008); C. Kehle and R. Unger, [arXiv:2402.10190](https://arxiv.org/abs/2402.10190); R. Marin, [arXiv:2411.17938](https://arxiv.org/abs/2411.17938); S. Czimek, [arXiv:2610.35836](https://arxiv.org/abs/2610.35836); J. Tapia del Moral, [arXiv:2611.34542](https://arxiv.org/abs/2611.34542); T. Mädler, R. Gannouji and E. Gallo, [arXiv:2503.24162](https://arxiv.org/abs/2503.24162); T. Mädler et al., [arXiv:2610.23486](https://arxiv.org/abs/2610.23486); G. J. Turiaci and Z. Wu, [arXiv:2609.26875](https://arxiv.org/abs/2609.26875); S. Aretakis, [arXiv:1310.1365](https://arxiv.org/abs/1310.1365); D. Baskin and F. Wang, [arXiv:1305.5273](https://arxiv.org/abs/1305.5273); P. Bizoń, T. Chmaj and A. Rostworowski, [arXiv:0812.4333](https://arxiv.org/abs/0812.4333); L. M. A. Kehrberger, [arXiv:2105.08079](https://arxiv.org/abs/2105.08079); V. Gautam, [arXiv:2412.17927](https://arxiv.org/abs/2412.17927); A. Rostworowski, [arXiv:2612.11693](https://arxiv.org/abs/2612.11693).

