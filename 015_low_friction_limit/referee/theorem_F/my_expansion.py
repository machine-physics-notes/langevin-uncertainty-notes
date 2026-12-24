"""Referee's own expansion for Theorem F.  NOT copied: forward (Fokker-Planck) operator in u = v - F, tilted with s, no variable z, no backward recursion.

friction gamma(x) = g + h1(x)/F + h2(x)/F^2 (h1, h2 with circle mean 0).  p = Gaussian(u) * q(x,u).
   0 = -F q_x - (a+A) q_x - (V' + (gamma-g) F) A q - gamma A a q + s (a+A) q - lam q,      a = d/du, A = u - d/du, eigenvalue of the tilted operator = s F + lam(s)
   <v> = F + lam'(0),  D = lam''(0)/2.
Basis He_n(u): a He_n = n He_{n-1}, A He_n = He_{n+1}.  Functions: {(k, n, j): complex rational} = sum e^{ikx} He_n s^j, j <= 2.
"""
import random, sys
from fractions import Fraction as Fr

J = 2


class C:
    __slots__ = ('re', 'im')
    def __init__(s, re, im=0): s.re, s.im = Fr(re), Fr(im)
    def __add__(s, o): return C(s.re + o.re, s.im + o.im)
    def __sub__(s, o): return C(s.re - o.re, s.im - o.im)
    def __mul__(s, o):
        if isinstance(o, C): return C(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)
        return C(s.re * o, s.im * o)
    def zero(s): return s.re == 0 and s.im == 0


def add(*fs):
    r = {}
    for f in fs:
        for k, v in f.items(): r[k] = r[k] + v if k in r else v
    return {k: v for k, v in r.items() if not v.zero()}


def sc(f, q): return {k: v * q for k, v in f.items()} if q != 0 else {}
def mul(w, f):
    """w(x) = {k: C}"""
    r = {}
    for l, b in w.items():
        for (k, n, j), v in f.items():
            t = b * v; key = (k + l, n, j)
            r[key] = r[key] + t if key in r else t
    return {k: v for k, v in r.items() if not v.zero()}
def dx(f): return {(k, n, j): v * C(0, k) for (k, n, j), v in f.items() if k}
def lo(f): return {(k, n - 1, j): v * n for (k, n, j), v in f.items() if n}
def up(f): return {(k, n + 1, j): v for (k, n, j), v in f.items()}
def num(f): return {(k, n, j): v * n for (k, n, j), v in f.items() if n}
def st(f): return {(k, n, j + 1): v for (k, n, j), v in f.items() if j < J}
def spoly(p, f):
    """multiply by polynomial in s given as list of Fractions"""
    r = {}
    for i, c in enumerate(p):
        if c:
            for (k, n, j), v in f.items():
                if i + j <= J:
                    key = (k, n, i + j); t = v * c
                    r[key] = r[key] + t if key in r else t
    return {k: v for k, v in r.items() if not v.zero()}


# functions of x alone
def fx(cos, sin):
    r = {}
    for k, a in cos.items():
        for q in (k, -k): r[q] = r.get(q, C(0)) + C(Fr(a) / 2)
    for k, a in sin.items():
        r[k] = r.get(k, C(0)) + C(0, -Fr(a) / 2); r[-k] = r.get(-k, C(0)) + C(0, Fr(a) / 2)
    return {k: v for k, v in r.items() if not v.zero()}
def xd(w): return {k: v * C(0, k) for k, v in w.items() if k}
def xi(w): assert 0 not in w; return {k: v * C(0, Fr(-1, k)) for k, v in w.items()}
def xadd(*ws):
    r = {}
    for w in ws:
        for k, v in w.items(): r[k] = r.get(k, C(0)) + v
    return {k: v for k, v in r.items() if not v.zero()}
def xs(w, q): return {k: v * Fr(q) for k, v in w.items()} if q else {}
def xm(w, y):
    r = {}
    for k, v in w.items():
        for l, z in y.items(): r[k + l] = r.get(k + l, C(0)) + v * z
    return {k: v for k, v in r.items() if not v.zero()}
def av(w):
    c = w.get(0, C(0)); assert c.im == 0; return c.re


def expand(V, h1, h2, g, N):
    """returns lists of coefficients (powers of 1/F) of <v>/F and g D"""
    dV = xd(V); gam = {1: h1, 2: h2}
    q, lam = [], []
    osc = {}                                              # part of q_m with k != 0
    for m in range(N + 1):
        # right side of the equation for d_x q_{m+1} with c_m = 0, lam_m = 0; what c_m(u) and lam_m add is put in by hand below
        t = []
        if osc:
            t += [sc(dx(add(lo(osc), up(osc))), Fr(-1)), sc(mul(xadd(dV, h1), up(osc)), Fr(-1)), sc(num(osc), -g), st(add(lo(osc), up(osc)))]
            t.append(sc(spoly(lam[0], osc), Fr(-1)))
        for i in range(1, m): t.append(sc(spoly(lam[i], q[m - i]), Fr(-1)))
        for j in (1, 2):
            if m - j >= 0:
                if gam.get(j + 1): t.append(sc(mul(gam[j + 1], up(q[m - j])), Fr(-1)))
                if gam.get(j): t.append(sc(mul(gam[j], num(q[m - j])), Fr(-1)))
        base = add(*t) if t else {}
        base0 = {k: v for k, v in base.items() if k[0] == 0}
        c0 = {(0, 0, 0): C(1)} if m == 0 else {k: v for k, v in q[0].items()}       # q_0 = c_0(u) has no x dependence
        cm = {(0, 0, 0): C(1)} if m == 0 else {}
        lm = [Fr(0)] * (J + 1)
        def extra(cm, lm):                                 # x-independent part added by c_m and lam_m
            l0 = lm if m == 0 else lam[0]
            t = [sc(num(cm), -g), st(add(lo(cm), up(cm))), sc(spoly(l0, cm), Fr(-1))]
            if m > 0: t.append(sc(spoly(lm, c0), Fr(-1)))
            return add(*t)
        for j in range(J + 1):
            while True:
                r = {k: v for k, v in add(base0, extra(cm, lm)).items() if k[2] == j}
                if not r: break
                (k0, n, _), v = max(r.items(), key=lambda t: t[0][1])
                if n == 0:
                    assert v.im == 0
                    lm = list(lm); lm[j] += v.re
                else:
                    cm = add(cm, {(0, n, j): v * (1 / (g * n))})
        R = add(base, extra(cm, lm), sc(mul(xadd(dV, h1), up(cm)), Fr(-1)))
        assert not any(k[0] == 0 for k in R), 'mean left'
        q.append(add(osc, cm)); lam.append(lm)
        osc = {(k, n, j): v * C(0, Fr(-1, k)) for (k, n, j), v in R.items()}
    v = [Fr(0)] * (N + 2); v[0] = Fr(1)
    for m in range(N + 1): v[m + 1] += lam[m][1]
    gD = [g * lam[m][2] for m in range(N + 1)]
    return v[:N + 1], gD


def ratio(a, b):
    q = []
    for k in range(len(a)): q.append(a[k] - sum(q[i] * b[k - i] for i in range(k)))
    return q


if __name__ == '__main__':
    rnd = random.Random(20261224)
    f = lambda: Fr(rnd.randint(-12, 12), 7)
    N = 4
    allok = True
    for t in range(int(sys.argv[1]) if len(sys.argv) > 1 else 3):
        V = fx({1: f(), 3: f()}, {1: f(), 2: f()})
        g = Fr(rnd.randint(1, 40), 13)
        h = fx({1: f(), 2: f()}, {1: f(), 3: f()})
        h = xadd(h, xs(V, -av(xm(h, V)) / av(xm(V, V))))
        assert av(xm(h, V)) == 0
        k = xi(h)
        v, D = expand(V, h, {}, g, N); q = ratio(D, v)
        VV, kV, kk = av(xm(V, V)), av(xm(k, V)), av(xm(k, k))
        ok = v[1:] == [0, 0, 0, -(VV + kV)] and D[1:] == [0, 0, 0, kk + 7 * kV + 7 * VV] and q[1:] == [0, 0, 0, kk + 8 * kV + 8 * VV]
        # best profile
        hb = xs(xd(V), -4); vb, Db = expand(V, hb, {}, g, N); qb = ratio(Db, vb)
        okb = qb[1:] == [0, 0, 0, -8 * VV] and vb[4] == 3 * VV and Db[4] == -5 * VV
        # +4 V' : statement F2
        hp = xs(xd(V), 4); vp, Dp = expand(V, hp, {}, g, N); qp = ratio(Dp, vp)
        okp = qp[1:] == [0, 0, 0, 56 * VV]
        # k orthogonal to V (F4): friction part h = second derivative-type profile with <kV> = 0 and <hV> = 0
        k0 = fx({5: f()}, {4: f()}); h0 = xd(k0); assert av(xm(k0, V)) == 0 and av(xm(h0, V)) == 0
        v0, D0 = expand(V, h0, {}, g, N); q0 = ratio(D0, v0)
        ok0 = q0[1:] == [0, 0, 0, av(xm(k0, k0)) + 8 * VV]
        # extension: friction g + h/F + g eta/F^2 with <hV> = 0, eta arbitrary of mean 0
        eta = fx({1: f(), 2: f()}, {1: f(), 2: f()}); eV = av(xm(eta, V))
        v2, D2 = expand(V, h, xs(eta, g), g, N); q2 = ratio(D2, v2)
        ok2 = v2[1:] == [0, 0, 0, -(VV + kV) + eV] and D2[1:] == [0, 0, 0, kk + 7 * kV + 7 * VV - 3 * eV] and q2[1:] == [0, 0, 0, kk + 8 * kV + 8 * VV - 4 * eV]
        v3, D3 = expand(V, {}, xs(V, 4 * g), g, N); q3 = ratio(D3, v3)
        ok3 = q3[1:] == [0, 0, 0, -8 * VV]
        print(f'case {t}: g = {g}, <V^2> = {VV}, <kV> = {kV}, <k^2> = {kk}: Theorem F (v, gD, Q/2) {ok}; h = -4V\' -> -8, +3, -5 {okb}; h = +4V\' -> +56 {okp}; <kV> = 0 -> k^2 + 8 V^2 {ok0}; '
              f'extension with eta/F^2 {ok2}; friction g(1 + 4V/F^2) -> -8 {ok3}')
        allok &= ok and okb and okp and ok0 and ok2 and ok3
    print('ALL OK' if allok else 'MISMATCH')
