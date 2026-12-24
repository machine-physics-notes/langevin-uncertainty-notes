"""Exact (Gaussian rational) execution of the scheme of step (d), written by the referee.
A function is a dict {(k, n): coefficient} for exp(ikx) z^n.  G_0 f = (z - g C) f_x + (U - g z) f_z + g c f_zz,  U = -V' + g^2 C.
expand(R, N) returns chi_0..chi_{N+1} and r_0..r_N with d_x chi_{k+1} + G_0 chi_k = R delta_{k0} - r_k and d_x chi_0 = 0.
"""
import random
from fractions import Fraction as Q


class Z:                                  # Gaussian rational
    __slots__ = ('a', 'b')

    def __init__(s, a, b=0):
        s.a, s.b = Q(a), Q(b)

    def __add__(s, o): return Z(s.a + o.a, s.b + o.b)
    def __mul__(s, o): return Z(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a)
    def zero(s): return s.a == 0 and s.b == 0


def add(*fs):
    r = {}
    for f in fs:
        for key, v in f.items():
            r[key] = r[key] + v if key in r else v
    return {k: v for k, v in r.items() if not v.zero()}


def mul(f, h):
    r = {}
    for (k, n), v in f.items():
        for (l, m), w in h.items():
            key = (k + l, n + m)
            p = v * w
            r[key] = r[key] + p if key in r else p
    return {k: v for k, v in r.items() if not v.zero()}


def sc(f, q):
    q = q if isinstance(q, Z) else Z(q)
    return {k: v * q for k, v in f.items()} if not q.zero() else {}


dx = lambda f: {(k, n): v * Z(0, k) for (k, n), v in f.items() if k}
dz = lambda f: {(k, n - 1): v * Z(n) for (k, n), v in f.items() if n}
one = {(0, 0): Z(1)}
zz = {(0, 1): Z(1)}


def avx(f): return {(k, n): v for (k, n), v in f.items() if k == 0}


def primitive(f):
    assert all(k != 0 for k, _ in f), 'circle average not zero'
    return {(k, n): v * Z(0, Q(-1, k)) for (k, n), v in f.items()}


def gauss(f):
    """mean over standard Gaussian of a function of z only"""
    s = Z(0)
    for (k, n), v in f.items():
        assert k == 0
        if n % 2 == 0:
            d = 1
            for j in range(1, n, 2):
                d *= j
            s = s + v * Z(d)
    return s


def ou_solve(p, g):
    """polynomial a with g (a'' - z a') = p (Gaussian mean of p must be 0)"""
    a = {}
    p = dict(p)
    while p:
        n = max(m for _, m in p)
        if n == 0:
            raise ValueError('Gaussian mean not removed')
        t = {(0, n): p[(0, n)] * Z(Q(-1, n) / g)}
        a = add(a, t)
        lt = add(sc(dz(dz(t)), g), sc(mul(zz, dz(t)), -g))
        p = add(p, sc(lt, -1))
    return a


class Model:
    def __init__(s, V, c, g):
        s.V, s.c, s.g = V, c, Q(g)
        s.C = primitive(add(c, sc(one, -1)))
        s.U = add(sc(dx(V), -1), sc(s.C, s.g ** 2))
        s.A = add(zz, sc(s.C, -s.g))
        s.B = add(s.U, sc(zz, -s.g))

    def G0(s, f):
        return add(mul(s.A, dx(f)), mul(s.B, dz(f)), sc(mul(s.c, dz(dz(f))), s.g))

    def expand(s, R, N):
        chi, r = [], []
        tilde = {}                        # part with zero circle average
        rhs = R
        for k in range(N + 1):
            # average of rhs - r_k - G0(tilde + alpha) must vanish
            p = avx(add(rhs, sc(s.G0(tilde), -1)))
            rk = gauss(p)
            alpha = ou_solve(add(p, sc(one, rk * Z(-1))), s.g)
            f = add(tilde, alpha)
            chi.append(f)
            r.append(rk)
            tilde = primitive(add(rhs, sc(one, rk * Z(-1)), sc(s.G0(f), -1)))
            rhs = {}
        chi.append(tilde)
        # verify all equations exactly
        assert not dx(chi[0])
        for k in range(N + 1):
            e = add(dx(chi[k + 1]), s.G0(chi[k]), sc(R, -1) if k == 0 else {}, sc(one, r[k]))
            assert not e, 'equation fails'
        return chi, r

    def mean(s, f):
        v = gauss(avx(f))
        assert v.b == 0
        return v.a


def real(coefs):
    """coefs {j: (a, b)}: sum a cos jx + b sin jx"""
    f = {}
    for j, (a, b) in coefs.items():
        f = add(f, {(j, 0): Z(Q(a) / 2, -Q(b) / 2), (-j, 0): Z(Q(a) / 2, Q(b) / 2)})
    return f


def test(V, c, g, N, label):
    m = Model(V, c, g)
    chi, r = m.expand(dx(V), N)
    vser = [Q(1)] + [Q(0)] * (N + 1)
    for k in range(N + 1):
        if k + 1 <= N + 1:
            vser[k + 1] = -r[k].a / m.g   # <v>/F = 1 - <V'>/(g F)
    # P = c (1 + phi_z)^2 as a series in 1/F
    s = [one] + [dz(chi[k]) for k in range(1, N + 1)]
    assert not dz(chi[0])
    gd = [Q(0)] * (N + 1)
    for j in range(N + 1):
        P = {}
        for a in range(j + 1):
            P = add(P, mul(s[a], s[j - a]))
        P = mul(m.c, P)
        if not P:
            continue
        _, rr = m.expand(P, N - j)
        for k, x in enumerate(rr):
            assert x.b == 0
            gd[j + k] += x.a
    q = []                                 # Q/2 = gd / vser
    for n in range(N + 1):
        q.append(gd[n] - sum(q[i] * vser[n - i] for i in range(n)))
    cV, C2, V2 = m.mean(mul(c, V)), m.mean(mul(m.C, m.C)), m.mean(mul(V, V))
    W = m.mean(mul(V, m.C)) + m.mean(mul(mul(m.C, m.C), dx(V)))
    g = m.g
    ok2 = (vser[2] == cV, gd[2] == g * g * C2 - 3 * cV, q[2] == g * g * C2 - 4 * cV)
    ok3 = (vser[3] == -g * W, gd[3] == 7 * g * W, q[3] == 8 * g * W) if N >= 3 else ()
    print(f'{label}, g = {g}: orders 0, 1 vanish: {vser[1] == 0 and gd[0] == 1 and gd[1] == 0};  order 2 as in Theorem E (v, gD, Q/2): {ok2};  order 3 = (-1, 7, 8) g (<VC> + <C^2 V\'>): {ok3}')
    if N >= 4:
        print(f'      order 4: v {float(vser[4]):+.6f}, gD {float(gd[4]):+.6f}, Q/2 {float(q[4]):+.6f};  in units of <V^2>: {vser[4]/V2}, {gd[4]/V2}, {q[4]/V2}')
    return vser, gd, q


if __name__ == '__main__':
    random.seed(7)
    R = lambda: Q(random.randint(-9, 9), 10)
    for t in range(3):
        V = real({1: (R(), R()), 2: (R(), R()), 3: (R(), R())})
        c = add(one, real({1: (R() / 4, R() / 4), 2: (R() / 4, R() / 4), 3: (R() / 8, R() / 8)}))
        test(V, c, Q(random.randint(1, 30), 10), 3, f'random V and c, three harmonics, no. {t + 1}')
    for t in range(3):
        V = real({1: (R(), R()), 2: (R(), R()), 3: (R(), R())})
        test(V, one, Q(random.randint(1, 40), 10), 5, f'constant friction, random V, no. {t + 1}')
