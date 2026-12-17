"""Chebyshev-Lobatto transverse U-series and complex-contour cross-checks for PC-90160.

Constructs U-series coefficients through order five and evolves the doubled left system
along upper and lower complex t-contours for two-pulse flat profiles (including unbounded
phase-rotation speed near pulse onset) to verify the fifth-order Hawking-mass cubic kernel.
"""
import numpy as np
from scipy.fft import dct
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from numpy.polynomial.chebyshev import chebint, chebder

ORDER = 5
ELECTRIC = 64.0


def largest(z):
    return float(np.max(np.abs(z)))


class Grid:
    def __init__(self, onset, n):
        self.n = n
        self.knots = np.array(([0.] if onset else []) + [onset, .5, 1.])
        self.width = np.diff(self.knots)[:, None]
        self.x = (1 - np.cos(np.arange(n+1) * np.pi/n))/2
        self.b = (len(self.width)-2)*(n+1) + n//2
        self.start = (len(self.width)-2)*(n+1)

    def coefficients(self, y):
        a = dct(y.reshape(-1, len(self.width), self.n+1)[..., ::-1], type=1)/self.n
        a[..., [0, -1]] *= .5
        return a

    @staticmethod
    def values(a):
        a[..., 1:-1] *= .5
        return dct(a, type=1)[..., ::-1]

    def dv(self, y):
        a = chebder(self.coefficients(y), axis=-1)
        a = np.pad(a, ((0, 0), (0, 0), (0, 1)))
        return (self.values(a)*2/self.width).reshape(y.shape)

    def primitive(self, y):
        a = chebint(self.coefficients(y), axis=-1)
        # T_(n+1) = T_(n-1) at these nodes.
        a[..., -3] += a[..., -1]
        z = self.values(a[..., :-1])*self.width/2
        z -= z[..., :1].copy()
        z[:, 1:, :] += np.cumsum(z[:, :-1, -1:], axis=1)
        return z.reshape(y.shape)


class Jet:
    """Ordinary truncated series with a vector of collocation values per row."""
    __array_priority__ = 1000

    def __init__(self, rows):
        self.c = np.asarray(rows)

    @staticmethod
    def lift(a):
        if isinstance(a, Jet):
            return a
        z = np.atleast_1d(a)
        return Jet(np.concatenate((z[None, :], np.zeros((ORDER, z.size)))))

    def __add__(self, y):
        return Jet(self.c+self.lift(y).c)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.c)

    def __sub__(self, y):
        return self+(-y)

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        b = self.lift(y).c
        return Jet([np.sum(self.c[:i+1]*b[i::-1], axis=0) for i in range(ORDER+1)])

    __rmul__ = __mul__

    def inv(self):
        z = [1/self.c[0]]
        for i in range(1, ORDER+1):
            z.append(-z[0]*sum(self.c[j]*z[i-j] for j in range(1, i+1)))
        return Jet(z)

    def __truediv__(self, y):
        return self*self.lift(y).inv()

    def __rtruediv__(self, y):
        return y*self.inv()

    def __pow__(self, n):
        return self if n == 1 else self*(self**(n-1))

    def exp(self):
        z = [np.exp(self.c[0])]
        for i in range(1, ORDER+1):
            z.append(sum(j*self.c[j]*z[i-j] for j in range(1, i+1))/i)
        return Jet(z)

    def du(self):
        return Jet([j*self.c[j] for j in range(1, ORDER+1)]+[0*self.c[0]])

    def iu(self):
        return Jet([0*self.c[0]]+[self.c[j-1]/j for j in range(1, ORDER+1)])

    def bar(self):
        # Coefficient conjugation. After complex evaluation the variable is unchanged.
        return Jet(self.c.conj())

    def sq(self):
        return Jet((self*self.bar()).c.real)

    def im(self):
        return Jet(self.c.imag)

    def re(self):
        return Jet(self.c.real)

    def at(self, j):
        return Jet(self.c[:, [j]])


def cone(grid, amplitude, twist):
    # Two flat pulses, with an optional vacuum prefix. On each pulse the
    # angle is -6x + twist/x. Its derivative can be unbounded at onset.
    x = grid.x[1:-1]
    base = np.zeros_like(grid.width*grid.x, dtype=complex)
    base[-2:, 1:-1] = np.exp(4-1/(x*(1-x))+1j*(-6*x+twist/x))
    base[-2] *= amplitude
    base[-1] *= np.exp(.61j)
    integ = grid.primitive

    def toward_end(y):
        z = integ(y)
        return z-z[-1]

    def evaluate(second):
        field = base.copy()
        field[-1] *= second
        field = field.ravel()
        h = grid.dv(field)
        r = np.ones_like(field.real)
        for _ in range(40):
            slope = toward_end(-r*abs(h)**2)
            new = 1+toward_end(slope)
            if largest(r-new) < 2e-15:
                break
            r = new
        else:
            raise AssertionError("initial Volterra iteration")
        charge = ELECTRIC*integ(r*r*(field*h.conj()).imag)
        return charge, r, slope, field

    second = brentq(lambda s: evaluate(s)[0][-1]-1, .01, .12, xtol=2e-15)
    charge, r, slope, field = evaluate(second)
    D = r[0]/slope[0]+integ(1-(charge/r)**2)
    assert min(r) > 0 and min(D) > 0 and slope[0] > 0
    assert abs(charge[-1]-1) < 1e-12 and abs(slope[-1])+abs(r[-1]-1) < 1e-12
    return r, slope, field, D


def test(onset, amp, twist, n):
    grid = Grid(onset, n)
    b, start, e = grid.b, grid.start, ELECTRIC
    r0, slope, phi, D = cone(grid, amp, twist)
    a = -1/(4*slope[0])
    r, z, L = map(Jet.lift, (r0, phi, np.zeros_like(r0)))

    def intV(y, base=0):
        j = Jet(grid.primitive(y.c))
        return j-j.at(base)

    def dV(y):
        return Jet(grid.dv(y.c))

    # PROBLEM.md as written, with no transformed equations in the recursion.
    for j in range(ORDER+1):
        E, h0, q0 = L.exp(), dV(z), dV(r)
        Q = e*intV(r**2*(z*h0.bar()).im())
        Aold = -intV(E*Q/(2*r**2))
        nu = (a*r.at(0)+intV(E*(-1+(Q/r)**2))/4)/r
        B = -intV(nu*h0+1j*e*E*Q*z/(4*r))/r
        zu = B-1j*e*Aold*z
        Lu = intV(2*nu*q0/r**2+E*(1-2*(Q/r)**2)/(2*r**2)-2*(B*h0.bar()).re())
        if j < ORDER:
            for y, u in [(r, nu), (z, zu), (L, Lu)]:
                y.c[j+1] = u.c[j]/(j+1)

    # v_V equals r'_0 through the first pulse and is constant thereafter.
    # r'_0 is flat relative to its value at this join.
    vv = slope.copy()
    vv[-(n+1):] = slope[-(n+1)]
    assert min(vv) > 0
    beta = nu.at(b)
    gauge = (1j*e*Aold.at(b).iu()).exp()
    A = (Aold-Aold.at(b))/beta
    p, q, G = nu/beta, q0/vv, -E/(4*beta*vv)
    k, m = G/p, r*(1-p*q/G)/2
    f = 1-2*m/r
    Phi, chi, h = gauge*z, gauge*B/beta, gauge*h0/vv
    psi = r*Phi
    P = gauge*(nu*z+r*B)/beta
    X = P-p*psi/r
    gt = G.du()/(G*beta)

    def dt(y):
        return y.du()/beta

    def integ(y, base=start):
        return intV(y*vv, base)

    # Test through U^3, allowing two derivatives of fifth-order input.
    errors = {}
    def check(name, left, right):
        x, y = Jet.lift(left).c, Jet.lift(right).c
        errors[name] = max(largest(x[j]-y[j])/(1+max(largest(x[j]), largest(y[j])))
                           for j in range(ORDER-1))

    check("boundary", r.at(0), r0[0]+Jet.lift(a).iu())
    check("corner slope", q0.at(0), slope[0])
    check("initial D", Jet.lift(-4*r0*nu.c[0]), D)
    check("t normalization", dt(r), p)
    check("gauge", dt(Phi)+1j*e*A*Phi, chi)
    check("P", dt(psi)+1j*e*A*psi, P)
    check("p_v", p-p.at(b), integ((G-p*q)/r-G*Q**2/r**3, b))
    check("g_tv", gt-gt.at(start),
          integ(2*p*q/r**2-2*G*(1-2*(Q/r)**2)/r**2-2*(chi*h.bar()).re()))
    check("A_v", A, integ(2*G*Q/r**2, b))
    check("Q_v", Q, e*integ(r**2*(Phi*h.bar()).im()))
    check("chi_v", chi-chi.at(start), integ(-(p*h+q*chi)/r+1j*e*G*Q*Phi/r**2))
    check("D_t h", dt(h)+1j*e*A*h, -(p*h+q*chi)/r-1j*e*G*Q*Phi/r**2)
    check("C", dt(p)-p*gt, -r*chi.sq())
    check("ray", q/G-(q/G).at(start), -integ(r*h.sq()/G))
    check("m_v", m, integ(r**2*h.sq()/(2*k)+q*Q**2/(2*r**2)))
    check("m_t", dt(m), f*X.sq()/(2*p)+p*Q**2/(2*r**2))
    check("Q_t", dt(Q), -e*(psi*P.bar()).im())
    check("k_t", dt(k), k*X.sq()/(p*r))
    check("p exp", p, integ(k*(2*m/r**2-Q**2/r**3), b).exp())
    W = p*k*(2*m/r**3-Q**2/r**4+1j*e*Q/r**2)*psi
    check("left P", P, integ(W))
    check("right P with boundary", P-P.at(-1), integ(W, -1))
    # The sample is not glued. Retain the boundary term and test where
    # the extremal identity first stops being forced.
    assert abs(P.c[0, -1]) > 1e-6
    assert largest((q-k*(1-1/r)**2).c[:2, -1]) < 2e-9
    # m_t + d_t(1/(2r)) has a double zero at the last sphere.
    assert largest((m+1/(2*r)-1).c[:3, -1]) < 2e-9
    # A separately initialized scalar-free terminal orbit in (4).
    zend = r.at(-1)
    mend = .5+(p.at(-1)/(2*zend**2)*beta).iu()
    check("vacuum endpoint", 1-2*mend/zend, (1-1/zend)**2)

    F = r0*phi
    FV = grid.dv(F)
    I = grid.primitive(abs(FV)**2/vv)
    J = e*grid.primitive((F*FV.conj()).imag)
    w = r.at(b)+(r0-r0[b])
    m2 = (I-abs(F)**2/w)/2
    terms = [I*F/w**3, -abs(F)**2*F/w**4, 1j*e*J*F/w**2]
    pieces = [integ(term).at(b) for term in terms]
    K = sum(pieces)
    # Compare formal series, not values at a single time. Scale U by
    # 0.02 so that high coefficients do not dominate comparisons.
    weights = .02**np.arange(ORDER-1)[:, None]
    def size(y):
        return largest(y.c[:ORDER-1, :b+1]*weights)
    residuals = np.array([size(m-m2), size(P.at(b)-K)])
    # Sign/normalization controls. Removing any cubic term should be detectable.
    sensitivity = min(size(y) for y in pieces)/residuals[1]
    worst = max(errors, key=errors.get)
    print(f"V*={onset:.3f} A={amp:.5f} n={n} worst={worst} {errors[worst]:.3g}"
          f" mass={residuals[0]:.4g} cubic={residuals[1]:.4g} control={sensitivity:.2f}")
    assert errors[worst] < 2e-8, errors
    return residuals, sensitivity


def complex_path(amp, n=128):
    """Left evolution on the first panel alone. The second pulse fixes the
    initial geometry. Use finite test heights, not the proof's asymptotic scales.
    """
    grid = Grid(.125, n)
    radius, slope, phi, D = cone(grid, amp, .35)
    panel = slice(grid.start, grid.start+n+1)
    r, vv, z, D = [x[panel] for x in (radius, slope, phi, D)]
    grid.width = grid.width[-2:-1]
    def primitive(y):
        return grid.primitive(y*vv)

    F = r*z
    Fv = grid.dv(F)/vv
    I = primitive(abs(Fv)**2)
    J = ELECTRIC*primitive((F*Fv.conj()).imag)
    k = r/(D*vv)
    m = r*(1-1/k)/2
    y0 = np.stack([r, k, m, J, F, F.conj()]).ravel()
    T = r[0]
    v = r-T
    mid = n//2
    b = v[mid]
    ie = 1j*ELECTRIC

    def field(y, get_P=False):
        R, K, M, Q, u, dual = y.reshape(6, -1)
        logp = primitive(K*(2*M/R**2-Q**2/R**3))
        p = np.exp(logp-logp[mid])
        g = p*K
        H = 2*M/R**3-Q**2/R**4
        A, P, Pdual = primitive(np.array([2*g*Q/R**2, g*(H+ie*Q/R**2)*u,
                                           g*(H-ie*Q/R**2)*dual]))
        if get_P:
            return P[mid], Pdual[mid]
        A -= A[mid]
        XX = (P-p*u/R)*(Pdual-p*dual/R)
        return np.stack([p, K*XX/(p*R), (1-2*M/R)*XX/(2*p)+p*Q**2/(2*R**2),
                         -ELECTRIC*(u*Pdual-dual*P)/(2j),
                         P-ie*A*u, Pdual+ie*A*dual]).ravel()

    def advance(y, step):
        result = solve_ivp(lambda _, state: step*field(state), (0, 1), y,
                           method='DOP853', atol=2e-15, rtol=3e-13)
        assert result.success
        return result.y[:, -1]

    initial = advance(y0, b-T)
    values, errors = [], []
    for height in [1j*b/3, -1j*b/3]:
        t = -.6*b+height
        y = advance(advance(initial, height), t-b-height)
        P, Pdual = field(y, True)
        values.append((P, Pdual))
        w = t+v
        approx = primitive(I*F/w**3-abs(F)**2*F/w**4+ie*J*F/w**2)[mid]
        errors.append(abs(P-approx))
        assert abs(y[mid]-(t+b)) < 1e-12
    np.testing.assert_allclose(values[0], np.conj(values[1][::-1]), rtol=1e-8, atol=1e-14)
    print(f"two paths, A={amp:g}, |P-K| at upper/lower heights", [float(x) for x in errors])
    return np.array(errors)


def main():
    for onset, twist in [(0., .0), (.125, .35)]:
        for n in (160, 224):
            samples = [test(onset, .008/2**j, twist, n) for j in range(4)]
            rates = np.log2(np.array([v for v, _ in samples[:-1]])/
                            np.array([v for v, _ in samples[1:]]))
            print("observed mass and cubic orders", rates.round(4).tolist())
            assert largest(rates[-1]-[4, 5]) < .15 and samples[-1][1] > 5
    errors = np.array([complex_path(.002/2**j) for j in range(3)])
    rates = np.log2(errors[:-1]/errors[1:])
    print("observed orders on the two paths", rates.round(4).tolist())
    assert largest(rates[-1]-5) < .1
    print("INDEPENDENT U-SERIES CHECKS PASSED")


if __name__ == "__main__":
    main()
