#!/usr/bin/env python3
"""Offline exact checks for the spherical two-stream instability calculation.

Run with python3 -I -B verify_pc0047.py. No input files or packages needed.
The checks cover local identities and estimates. They do not decide analytic
existence, global causal structure, or validity of a gravity model.
"""
from fractions import Fraction as Q
from itertools import product
from random import Random


def check(condition, name):
    if not condition:
        raise AssertionError(name)


class Poly:
    """Sparse Laurent polynomials over the rationals in named variables."""
    def __init__(self, value):
        if isinstance(value, dict):
            self.terms = {m: Q(c) for m, c in value.items() if c}
        elif isinstance(value, str):
            self.terms = {((value, 1),): Q(1)}
        else:
            self.terms = {(): Q(value)} if value else {}

    @staticmethod
    def coerce(value):
        return value if isinstance(value, Poly) else Poly(value)

    def __add__(self, other):
        out = self.terms.copy()
        for m, c in self.coerce(other).terms.items():
            out[m] = out.get(m, 0) + c
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = {}
        for m, c in self.terms.items():
            for p, d in self.coerce(other).terms.items():
                v = dict(m)
                for x, e in p:
                    v[x] = v.get(x, 0) + e
                key = tuple(sorted((x, e) for x, e in v.items() if e))
                out[key] = out.get(key, 0) + c*d
        return Poly(out)

    __rmul__ = __mul__

    def inverse(self):
        check(len(self.terms) == 1, 'denominator must be a monomial')
        ((m, c),) = self.terms.items()
        return Poly({tuple((x, -e) for x, e in m): 1/c})

    def __truediv__(self, other):
        return self * self.coerce(other).inverse()

    def __rtruediv__(self, other):
        return self.inverse() * other

    def deriv(self, rates):
        """Directional derivative. Variables omitted from rates are constant."""
        out = Poly(0)
        for m, c in self.terms.items():
            for x, e in m:
                if x in rates:
                    out += Poly({m: c*e}) / Poly(x) * rates[x]
        return out


def residuals(fm_sign=-1, lapse_sign=-1, angular_factor=1):
    # n = D-2. Set X = F_r at fixed mass, distinct from Y = (grad r)^2.
    F, X, B, L, k, g, j, Br, Bm, Frr, Lu, kv, ru, mu = map(
        Poly, 'F X B L k g j Br Bm Frr Lu kv ru mu'.split())
    a = 2*k*L
    Fm = fm_sign*2/B
    Frm = -fm_sign*2*Br/(B*B)
    rv, Lv, mv = k*F, k*L*X, j/(2*k)
    ku = lapse_sign*k*g/(B*L)
    dv = dict(k=kv, L=Lv, F=X*rv + Fm*mv, B=Br*rv + Bm*mv)
    du = dict(k=ku, L=Lu, F=X*ru + Fm*mu)
    C, E = ru+L, mu+g*F/(2*L)
    yield 'radius constraint propagation', rv.deriv(du)+Lv-k*X*C-k*Fm*E
    yield 'mass constraint propagation', mv.deriv(du)+(g*F/(2*L)).deriv(dv)

    # Impose both constraints. The only nonzero base connection coefficients
    # are Gamma^u_uu = a_u/a and Gamma^v_vv = a_v/a.
    du.update(F=-X*L-Fm*g*F/(2*L), X=-Frr*L-Frm*g*F/(2*L))
    Huu = -Lu + L*a.deriv(du)/a
    Hvv = rv.deriv(dv)-rv*a.deriv(dv)/a
    Huv = rv.deriv(du)
    box = -2*Huv/a
    norm = 2*(Huu*Hvv + Huv*Huv)/(a*a)
    yield 'gradient norm', -2*(-L)*rv/a-F
    yield 'mixed Hessian', Huv+Lv
    yield 'uu field equation', -B*Huu-g
    yield 'vv field equation', -B*Hvv-j
    yield 'uv field equation', B*(-a*box-Huv)+a*B*X/2
    yield 'Hessian contraction', norm-X*X/2-2*g*j/(a*a*B*B)

    # Base scalar curvature from mixed log derivatives of k and L.
    R = 2*((ku/k).deriv(dv)+(Lv/L).deriv(du))/a
    yield 'base curvature', R+Frr-2*g*j*Bm/(a*a*B*B)
    # G2 = B X and G3 = 2 B in the reduced action. Here the r partial
    # holds Y fixed, so m_r|Y = B X/2 and m_Y = -B/2.
    fixed_Y = dict(B=Br+Bm*B*X/2, X=Frr+Frm*B*X/2)
    G2, G3 = B*X, 2*B
    G3Y = G3.deriv(dict(B=-Bm*B/2))
    yield 'angular field equation', (box*G3.deriv(fixed_Y)-G2.deriv(fixed_Y)
                                    -G3*R/2-angular_factor*(norm-box*box)*G3Y)


def contract(n, a, r, B, X, g, j, R, psi):
    """Raise all four indices explicitly in a null / orthonormal frame."""
    tensor = {}

    def insert(i, h, k, l, z):
        for b, c, s in ((i, h, 1), (h, i, -1)):
            for d, e, t in ((k, l, 1), (l, k, -1)):
                tensor[b, c, d, e] = tensor[d, e, b, c] = s*t*z

    insert(0, 1, 0, 1, -a*a*R/2)
    for i in range(2, n+2):
        insert(0, i, 0, i, g/(B*r))
        insert(1, i, 1, i, j/(B*r))
        insert(0, i, 1, i, a*X/(2*r))
        for h in range(2, i):
            insert(i, h, i, h, psi)
    dual = [1, 0] + list(range(2, n+2))
    ans = Q(0)
    for idx, z in tensor.items():
        raised = tuple(dual[i] for i in idx)
        ans += z*tensor[raised]*(-1/a)**sum(i < 2 for i in idx)
    return ans


def curvature_cases():
    rng = Random(470047)

    def pos():
        return Q(rng.randrange(1, 101), rng.randrange(1, 101))

    for n, shift, mask in product((2, 3, 4, 7, 12), (0, 1, 30, 300), range(4)):
        a, r, B = pos()/2**shift, pos(), pos()
        g, j = pos()*(mask & 1), pos()*(mask >> 1)
        X, R, psi = (pos()-pos() for _ in range(3))
        value = contract(n, a, r, B, X, g, j, R, psi)
        cross = 8*n*g*j/(a*a*B*B*r*r)
        base = R*R + 2*n*X*X/(r*r) + 2*n*(n-1)*psi*psi
        check(value == base+cross and value >= cross, 'Kretschmann contraction')
        check((value > base) == (mask == 3), 'one-stream control')
        yield 1


def horizons():
    # h(psi) = psi/(1-psi^q)^(1/q) in units of the model length.
    # At a horizon W=(2m)^q equals P. sign(F) = sign(P-W) for r>1.
    for D in range(4, 17):
        n = D-2
        q = D//2 if D % 2 == 0 else 1
        p = q*(n+1)

        def P(r):
            return r**p/(r**(2*q)-1)

        def Fr(r):
            return (n-1-(n+1)/r**(2*q))/r

        def check_root(r):
            W = P(r)
            # y=(1-F)^q. Differentiate at fixed W at y=1.
            y = r**(2*q)*W/(r**p+W)
            dy = y*(2*q/r - p*r**(p-1)/(r**p+W))
            check(y == 1 and -dy/q == Fr(r), 'implicit horizon derivative')

        for scale in (8, 80, 800):
            ri = 1 + Q(1, scale*p)
            mid = 2*ri - 1
            W = P(ri)
            check_root(ri)
            check(Fr(ri) < 0 and Fr(mid) < 0 and P(mid) < W, 'inner horizon')
            high = Q(2)
            while P(high) <= W:
                high *= 2
            check_root(high)
            check(Fr(high) > 0, 'outer horizon side')
            # Adding mass moves the simple inner root inward.
            lower = (ri+1)/2
            check(P(lower) > W*(1+Q(1,1000)) > P(ri), 'inward shift')
            yield 1


def shell_bounds():
    # In the units of horizons(), choose W so that 1-F peaks at r=2.
    # All comparisons use q-th powers of positive quantities. No roots
    # are rounded. This tests the existence bounds, not regular values.
    for D in range(4, 17):
        n = D-2
        q = D//2 if D % 2 == 0 else 1
        p = q*(n+1)
        W = Q((n-1)*2**p, 2)

        def compactness_power(r, t):
            # t is the fraction of the mass in the junction integral.
            return r**(2*q) * W*t**q / (r**p + W*t**q)

        peak = compactness_power(Q(2), Q(1))
        check(2*q == p*2**p/(2**p+W), 'shell compactness maximum')
        check(1 < peak < 4**q, 'shell trapped band')
        ratio = 1+Q(1, 16*q*(n+1))
        check(1 < ratio**(2*q)*peak < 4**q, 'upper junction barrier')
        for x in (Q(1, 256), Q(2**16)):
            # At these radii S/M <= (1 - C_M)^(-1/2) < ratio.
            check(compactness_power(x, 1) < (1-1/ratio**2)**q,
                  'shell two outer barriers')
        for r, m in product((Q(1,256), Q(1), Q(2), Q(7,2), Q(2**16)),
                            range(17)):
            t = Q(m,16)
            C = compactness_power(r, 1)
            Ct = compactness_power(r, t)
            check(t**q*C <= Ct <= C <= peak, 'convexity chord')
            if 0 < t < 1:
                check(Ct > t**q*C, 'reversed chord control')
            yield 1


def bootstrap():
    # x = exp(kappa*V/8). The strip integral is O(x^-3) and
    # the cross term is bounded below by a positive multiple of x.
    check(2*Q(7,15)*Q(15,16) == Q(7,8), 'decay rate')
    check(1-Q(1,15) >= 2*Q(7,15), 'exponential tangent bound')

    def works(g_exp, j_exp, lower, upper):
        return g_exp > lower and 2*upper > g_exp+j_exp

    check(works(12, 1, 9, 7), 'strip and curvature exponents')
    for bad in ((9, 1, 9, 7), (13, 1, 9, 7), (12, 2, 9, 7), (12, 1, 9, 6)):
        check(not works(*bad), 'invalid exponent accepted')
    for power, loss in product((2, 4, 10, 32, 128, 512), (1, 3, 128)):
        x = 2**power
        g, j = Q(1, x**12), Q(1, x)
        Lmin, Lmax = Q(1, loss*x**9), Q(loss, x**7)
        check(g/Lmin == Q(loss, x**3), 'lapse correction')
        check(g*j/Lmax**2 == Q(x, loss**2), 'curvature lower bound')
        yield 1


def main():
    identities = list(residuals())
    for name, residual in identities:
        check(not residual.terms, name)
    for change, target in ((dict(fm_sign=1), 'vv field equation'),
                           (dict(lapse_sign=1), 'uu field equation'),
                           (dict(angular_factor=-1), 'angular field equation')):
        check(dict(residuals(**change))[target].terms, 'mutation missed: '+target)
    print('PASS:', len(identities), 'symbolic identities,', sum(curvature_cases()),
          'tensor contractions,', sum(horizons()), 'horizon cases,',
          sum(shell_bounds()), 'shell cases,', sum(bootstrap()), 'scale cases')
    print('PASS: three equation mutations, four inadmissible exponents,'
          ' vacuum and one-stream controls')
    print('Scope: algebra and sample values only. No global evolution is certified.')


if __name__ == '__main__':
    main()
