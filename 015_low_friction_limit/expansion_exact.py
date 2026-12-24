"""Theorems E and F of PROOF.md, Step 7, in exact rational arithmetic: the recursion (d) is carried out for random profiles and compared with the formulas.
Friction g (c0 + c1/F), <c0> = 1, <c1> = 0, <V> = 0.  Checked are the coefficients of <v>/F, g D and Q/2 in powers of 1/F:
    Theorem E, order F^-2:         <cV>,  g^2 <C^2> - 3 <cV>,  g^2 <C^2> - 4 <cV>
    the next order, F^-3:          -g m,  7 g m + 2 g^3 <C^3>,  8 g m + 2 g^3 <C^3>       with m = <VC> + <C^2 V'>
    constant friction, F^-4:       -<V^2>,  7 <V^2>,  8 <V^2>
    Theorem F, friction g + h/F + g eta/F^2 with <hV> = 0, k' = h:   nothing up to F^-3, and at F^-4
                                   -(<V^2> + <kV> - <eta V>),  <k^2> + 7 <kV> + 7 <V^2> - 3 <eta V>,  <k^2> + 8 <kV> + 8 <V^2> - 4 <eta V>
    its two examples:              h = -4 V', eta = 0 gives -8 <V^2>;   h = 0, eta = b V gives (8 - 4 b) <V^2>
A function is a sum of a e^{ikx} z^n, stored as {(k, n): (real part, imaginary part)} with fractions.
usage: python expansion_exact.py [number of random cases, 6]       a few seconds, plain Python"""
import random
import sys
from fractions import Fraction as Fr


class P(dict):
    """sum over (k, n) of a e^{ikx} z^n, a = (re, im)"""
    def __add__(s, o):
        r = P(s)
        for k, (a, b) in o.items():
            c = r.get(k, (0, 0)); r[k] = (c[0] + a, c[1] + b)
        return P({k: v for k, v in r.items() if v != (0, 0)})
    def times(s, q):
        return P({k: (a * q, b * q) for k, (a, b) in s.items() if q})
    def __sub__(s, o): return s + o.times(Fr(-1))
    def __mul__(s, o):
        r = {}
        for (k, n), (a, b) in s.items():
            for (l, m), (c, d) in o.items():
                e = r.get((k + l, n + m), (0, 0)); r[k + l, n + m] = (e[0] + a * c - b * d, e[1] + a * d + b * c)
        return P({k: v for k, v in r.items() if v != (0, 0)})
    def dx(s): return P({(k, n): (-k * b, k * a) for (k, n), (a, b) in s.items() if k})
    def ix(s):
        assert all(k for k, n in s), 'circle average is not zero'
        return P({(k, n): (b / k, -a / k) for (k, n), (a, b) in s.items()})
    def dz(s): return P({(k, n - 1): (a * n, b * n) for (k, n), (a, b) in s.items() if n})
    def mean(s): return P({(k, n): v for (k, n), v in s.items() if k == 0})
    def gauss(s):
        """average over circle and standard Gaussian in z"""
        t = Fr(0)
        for (k, n), (a, b) in s.items():
            if k == 0 and n % 2 == 0:
                m = 1
                for j in range(1, n, 2): m *= j
                t += a * m; assert b == 0
        return t


ONE, Z = P({(0, 0): (Fr(1), Fr(0))}), P({(0, 1): (Fr(1), Fr(0))})


def trig(cos, sin, const=0):
    r = P({(0, 0): (Fr(const), Fr(0))}) if const else P()
    for k, a in cos.items(): r = r + P({(k, 0): (Fr(a) / 2, Fr(0)), (-k, 0): (Fr(a) / 2, Fr(0))})
    for k, a in sin.items(): r = r + P({(k, 0): (Fr(0), -Fr(a) / 2), (-k, 0): (Fr(0), Fr(a) / 2)})
    return r


def ladder(L, R, N):
    """chi_k and r_k with  d_x chi_{k+1} + sum_j L[j] chi_{k-j} = R 1_{k=0} - r_k,  chi_0 = 0 (R has circle average 0 or r_0 takes it).  L[j] = operator at order F^-j, as a function."""
    chi, r = [P()], []
    for k in range(N + 1):
        def rest():
            s = R if k == 0 else P()
            for j, op in enumerate(L):
                if 0 <= k - j < len(chi): s = s - op(chi[k - j])
            return s
        s = rest()
        # the free part alpha_k(z) of chi_k: g (a'' - z a') = circle average of s - r_k
        m, g = s.mean(), L[0].g
        alpha = P()
        while any(n for (_, n) in m):
            n = max(n for (_, n) in m)
            a = P({(0, n): (-m[0, n][0] / (g * n), Fr(0))})                # g (a'' - z a') = -g n a z^n + g n (n-1) a z^(n-2)
            alpha = alpha + a
            m = m - (a.dz().dz() - Z * a.dz()).times(g)
        r.append(m.get((0, 0), (Fr(0), 0))[0])
        chi[k] = chi[k] + alpha
        s = rest() - ONE.times(r[k])
        assert not s.mean(), (k, s.mean())
        chi.append(s.ix())
    return chi, r


def operators(V, cs, g):
    """the generator without F d_x, order by order in 1/F"""
    Cs = [(cs[0] - ONE).ix()] + [c.ix() for c in cs[1:]]
    def op(j):
        c, C = cs[j] if j < len(cs) else P(), Cs[j] if j < len(Cs) else P()
        def L(f):
            t = P()
            if j == 0: t = Z * f.dx() - V.dx() * f.dz() - (Z * f.dz()).times(g)
            t = t - (C * f.dx()).times(g) + (C * f.dz()).times(g * g) + (c * f.dz().dz()).times(g)
            return t
        L.g = g
        return L
    return [op(j) for j in range(max(1, len(cs)))]


def expand(V, cs, g, N=5):
    """V: function of x with average 0.  Friction g (c0 + c1/F + ...), cs = [c0, c1, ...].  Returns the coefficients of <v>/F, g D and Q/2 in powers of 1/F."""
    assert not V.mean() and cs[0].mean() == ONE and not any(c.mean() for c in cs[1:])
    L = operators(V, cs, g)
    mean = lambda R, n: ladder(L, R, n)[1]                                  # <R>_F = sum r_k F^-k
    phi, rV = ladder(L, V.dx(), N)
    v = [Fr(1)] + [Fr(0)] * N                                               # <v>/F = 1 - <V'>_F/(g F)
    for k in range(N): v[k + 1] -= rV[k] / g
    D = [Fr(0)] * (N + 1)
    one = [ONE] + [P()] * N
    pz = [(one[k] + phi[k].dz()) for k in range(N + 1)]
    for a in range(len(cs)):
        for i in range(N + 1):
            for j in range(N + 1 - i - a):
                f = cs[a] * pz[i] * pz[j]
                for k, x in enumerate(mean(f, N - a - i - j)): D[a + i + j + k] += x
    q = []                                                                  # Q/2 = g D / (<v>/F)
    for k in range(N + 1): q.append(D[k] - sum(q[i] * v[k - i] for i in range(k)))
    return v, D, q


def av(f): return f.gauss()


if __name__ == '__main__':
    rnd = random.Random(5)
    f = lambda: Fr(rnd.randint(-9, 9), 10)
    good = True
    for t in range(int(sys.argv[1]) if len(sys.argv) > 1 else 6):
        V = trig({1: f(), 2: f(), 3: f()}, {1: f(), 2: f()})
        c = trig({1: f() / 3, 2: f() / 3}, {1: f() / 3, 3: f() / 3}, 1)
        g = Fr(rnd.randint(1, 30), 10)
        C = (c - ONE).ix()
        v, D, q = expand(V, [c], g, 3)
        cV, C2, VC, C2V1, C3 = av(c * V), av(C * C), av(V * C), av(C * C * V.dx()), av(C * C * C)
        ok2 = (v[2], D[2], q[2]) == (cV, g * g * C2 - 3 * cV, g * g * C2 - 4 * cV) and v[1] == D[1] == q[1] == 0
        ok3 = (v[3], D[3], q[3]) == (-g * (VC + C2V1), 7 * g * (VC + C2V1) + 2 * g**3 * C3, 8 * g * (VC + C2V1) + 2 * g**3 * C3)
        v, D, q = expand(V, [ONE], g, 5)
        okc = (v[2:5], D[2:5], q[2:5]) == ([0, 0, -av(V * V)], [0, 0, 7 * av(V * V)], [0, 0, 8 * av(V * V)])
        h = trig({1: f(), 2: f()}, {1: f(), 2: f()})
        h = h - V.times(av(h * V) / av(V * V))                             # uncorrelated with V
        k = h.ix()
        eta = trig({1: f(), 2: f()}, {1: f(), 3: f()})                     # may be correlated with V
        V2, kV, k2, eV = av(V * V), av(k * V), av(k * k), av(eta * V)
        none = lambda s: s[1:4] == [0, 0, 0]
        ok4 = True
        for e, eV_ in ((P(), Fr(0)), (eta, eV)):
            v, D, q = expand(V, [ONE, h.times(1 / g), e], g, 4)
            ok4 &= none(v) and none(D) and none(q) and (v[4], D[4], q[4]) == (-(V2 + kV - eV_), k2 + 7 * kV + 7 * V2 - 3 * eV_, k2 + 8 * kV + 8 * V2 - 4 * eV_)
        L = operators(V, [ONE, h.times(1 / g), eta], g)                    # the stationary means used in the proof
        m = lambda f, n: ladder(L, f, n)[1]
        ek = av(eta * k)
        okm = (m(V, 2) == [0, 0, V2 + kV] and m(Z * V, 1) == [0, -V2] and m(Z * Z * h, 1) == [0, 0] and m(Z * h, 2) == [0, 0, -g * (k2 + kV)]
               and m(h, 3) == [0, 0, 0, g * (k2 + kV - ek)] and m(Z * eta, 1) == [0, -eV] and m(eta, 2) == [0, 0, eV + ek] and m(Z * k, 1) == [0, -kV] and m(h * V, 1) == [0, 0])
        v, D, q = expand(V, [ONE, V.dx().times(-4 / g)], g, 4)
        okF = none(v) and none(D) and none(q) and (v[4], D[4], q[4]) == (3 * V2, -5 * V2, -8 * V2)
        b = Fr(rnd.randint(-20, 40), 10)
        v, D, q = expand(V, [ONE, P(), V.times(b)], g, 4)
        okb = none(v) and none(D) and none(q) and q[4] == (8 - 4 * b) * V2
        print(f'case {t}, g = {g}: Theorem E {ok2}, next order {ok3}, constant friction -1, 7, 8 {okc}, Theorem F {ok4}, the averages in its proof {okm}, its examples -8 {okF} and 8 - 4 b with b = {b} {okb}')
        good &= ok2 and ok3 and okc and ok4 and okm and okF and okb
    print('all formulas confirmed' if good else 'MISMATCH')
