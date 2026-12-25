# 016: certified lower bound of g*l4(g) for ALL g >= G0 (up to infinity) and all A in [Ac-al, Ac+al], V = A cos x. Derivation: FAMILY.md, section "High end by one cell".
# levels scaled as f_n = s^n F_n, s = 1/g; everything is a polynomial in sig = s^2 in [0, 1/G0^2].      usage: asym.py Ac al G0 K N J JA
import sys, math, time, numpy as np
from scipy.linalg import lu_factor, lu_solve
from family import bessel, gram_mats, gam, U, UP
from flint import arb
import flint; flint.ctx.prec = 200
def xops(cosin, M, M2):                            # d_x and sin x acting on a cos (or sin) series, exact (M2 >= M + 1)
    D = np.zeros((M2, M)); Q = np.zeros((M2, M))
    for k in range(M):
        if cosin:
            D[k, k] = -k
            if k == 0: Q[1, 0] = 1
            else: Q[k + 1, k] = .5; Q[k - 1, k] += -.5 if k > 1 else 0
        elif k: D[k, k] = k; Q[k - 1, k] = .5; Q[k + 1, k] = -.5
    return D, Q
def certify(Ac, al, G0, K, N, J, JA, verbose=True):
    if not (0 <= Ac - al and al > 0 and G0 > 0): raise ValueError('needs Ac >= al > 0, G0 > 0')
    t0 = time.time(); M, M2, N2 = K + 1, K + 2, N + 1; sg = 1/G0**2*(1 + 1e-14); sc = h = sg/2; X = {True: xops(True, M, M2), False: xops(False, M, M2)}
    cosl = lambda par, n: (n % 2 == 0) == (par > 0); n1, n2 = J + 1, JA + 1
    # apply pieces of the scaled operator; f has shape (N+1, M), result (N2+1, M2). Up: row n gets sqrt(n) d f_{n-1}; Dn(row n) gets sqrt(n+1) (d + A sin) f_{n+1}
    def Up(par, f, a=False):
        r = np.zeros((N2 + 1, M2)); 
        for n in range(1, N2 + 1): D = X[cosl(par, n - 1)][0]; r[n] = math.sqrt(n)*((abs(D) if a else D) @ f[n - 1])
        return r
    def Dn(par, f, cD, cQ, rows, a=False):         # rows '0' or '+'
        r = np.zeros((N2 + 1, M2))
        for n in ([0] if rows == '0' else range(1, N)): D, Q = X[cosl(par, n + 1)]; r[n] = math.sqrt(n + 1)*(((abs(cD*D) + abs(cQ*Q)) if a else (cD*D + cQ*Q)) @ f[n + 1])
        return r
    num = np.arange(N2 + 1.0)[:, None]
    def emb(f): r = np.zeros((N2 + 1, M2)); r[:N + 1, :M] = f; return r
    def Mc(par, f, a=False):
        s_ = -1 if not a else 1; return num*emb(f) + s_*(Up(par, f, a) + Dn(par, f, 1, Ac, '0', a) + sc*Dn(par, f, 1, Ac, '+', a))
    def Vm(f, i0, i1, a=False):                    # v p1 scaled: row 0 F_1; row n>=1: sqrt(n) F_{n-1} (coefficient i0) + sig sqrt(n+1) F_{n+1} (coefficient i1 of sig)
        r = np.zeros((N2 + 1, M2)); r[0, :M] = i0*f[1]
        for n in range(1, N2 + 1): r[n, :M] += i0*math.sqrt(n)*f[n - 1]
        for n in range(1, N): r[n, :M] += i1*math.sqrt(n + 1)*f[n + 1]
        return r
    def solver(par):
        sz = (N + 1)*M; Mx = np.zeros((sz, sz))
        for q in range(sz): e = np.zeros(sz); e[q] = 1; Mx[:, q] = Mc(par, e.reshape(N + 1, M))[:N + 1, :M].ravel()
        keep = np.array([(cosl(par, n) or m > 0) and not (par > 0 and n == 0 and m == 0) for n in range(N + 1) for m in range(M)]); k = np.where(keep)[0]; S = Mx[np.ix_(k, k)]; L = lu_factor(S)
        def solve(b):
            x = np.zeros(sz); r = b[:N + 1, :M].ravel()[k]; y = lu_solve(L, r); y += lu_solve(L, r - S @ y); x[k] = y; return x.reshape(N + 1, M)
        return solve
    s1, s2 = solver(-1), solver(1); z0 = np.zeros((N + 1, M)); src0 = np.zeros((N2 + 1, M2)); src0[1, 0] = 1; e0 = float((arb(Ac).exp()/arb(Ac).bessel_i(arb(0))).upper())*UP
    ea = math.exp(al)*(1 + 1e-12); em = math.expm1(2*al)*(1 + 1e-12); e2 = 2*al*al*math.exp(2*al)*(1 + 1e-12); s0 = 1/G0*(1 + 1e-14); lvn = np.arange(N2 + 1)
    def res(par, P, rhs, rhsa):                    # returns norms (W, R0) summed over all coefficient functions
        W = R0 = 0.0
        for i in range(n1 + 1):
            for j in range(n2 + 1):
                g = lambda a, b: P.get((a, b), z0); T = [g(i, j), g(i - 1, j), g(i, j - 1), g(i - 1, j - 1)]
                if not any(t.any() for t in T) and not rhs(i, j).any(): continue
                r = rhs(i, j) - Mc(par, T[0]) + h*Dn(par, T[1], 1, Ac, '+') + al*(Dn(par, T[2], 0, 1, '0') + sc*Dn(par, T[2], 0, 1, '+')) + al*h*Dn(par, T[3], 0, 1, '+')
                b = rhsa(i, j) + Mc(par, abs(T[0]), True) + h*Dn(par, abs(T[1]), 1, Ac, '+', True) + al*(Dn(par, abs(T[2]), 0, 1, '0', True) + sc*Dn(par, abs(T[2]), 0, 1, '+', True)) + al*h*Dn(par, abs(T[3]), 0, 1, '+', True)
                if par > 0: r[0, 0] = 0
                r = abs(r) + gam(6*M2)*b; w = r[1:]*(s0**(lvn[1:] - 1.0)/np.sqrt(lvn[1:]))[:, None]
                W += math.sqrt(e0*float((w*w).sum())); R0 += math.sqrt(e0*float((r[0]**2).sum()))
        return W*ea*(1 + 1e-9), R0*ea*(1 + 1e-9)
    P1, P2 = {}, {}; g1 = lambda a, b: P1.get((a, b), z0); g2 = lambda a, b: P2.get((a, b), z0); O = np.zeros((N2 + 1, M2))
    for j in range(n2):
        for i in range(n1):
            P1[i, j] = s1((src0 if i == j == 0 else O) + h*Dn(-1, g1(i - 1, j), 1, Ac, '+') + al*(Dn(-1, g1(i, j - 1), 0, 1, '0') + sc*Dn(-1, g1(i, j - 1), 0, 1, '+')) + al*h*Dn(-1, g1(i - 1, j - 1), 0, 1, '+'))
    rhs2 = lambda i, j: Vm(g1(i, j), 1, sc) + Vm(g1(i - 1, j), 0, h); rhs2a = lambda i, j: Vm(abs(g1(i, j)), 1, sc) + Vm(abs(g1(i - 1, j)), 0, h)
    for j in range(n2):
        for i in range(n1):
            P2[i, j] = s2(rhs2(i, j) + h*Dn(1, g2(i - 1, j), 1, Ac, '+') + al*(Dn(1, g2(i, j - 1), 0, 1, '0') + sc*Dn(1, g2(i, j - 1), 0, 1, '+')) + al*h*Dn(1, g2(i - 1, j - 1), 0, 1, '+'))
    W1, R01 = res(-1, P1, lambda i, j: src0 if i == j == 0 else O, lambda i, j: src0 if i == j == 0 else O); W2, R02 = res(1, P2, rhs2, rhs2a)
    # functional g*l4 as a polynomial in t, for u^0 and u^1
    B, berr = bessel(2*M + 7, Ac); c, q = gram_mats(B, M); C, S = c[:M, :M], q[:M, :M]; f = abs(np.arange(M) - 1); Cx = .5*(c[1:M + 1, :M] + c[f, :M]) - B[1]*C; Sx = .5*(q[1:M + 1, :M] + q[f, :M]) - B[1]*S; Sx[0] = 0; Sx[:, 0] = 0
    pc = np.polynomial.polynomial; deg = 3*J + 2*N + 6; ge = (gam(40*M*N) + 8*U + berr)*UP; sp = [np.array([1.0])]
    for n in range(N + 2): sp.append(np.convolve(sp[-1], [sc, h]))
    A1 = {j: np.array([P1[i, j] for i in range(n1)]) for j in range(n2)}; A2 = {j: np.array([P2[i, j] for i in range(n1)]) for j in range(n2)}   # (i, level, mode)
    def bl(x, y, cosin, dw=False):                 # sum over i,k of t^{i+k} <x_i, y_k>
        G = (Cx if cosin else Sx) if dw else (C if cosin else S); Z = x @ G @ y.T; r = np.zeros(2*n1 - 1); a = abs(x).sum(1)[:, None]*abs(y).sum(1)[None]; e = 0.0
        for i in range(n1): r[i:i + n1] += Z[i]
        return r, 4*ge*float(a.sum())
    def add(tot, c, poly, n):                      # tot += c * sig^n * poly
        v = c*np.convolve(poly[0], sp[n]); tot[0][:len(v)] += v; tot[1] += abs(c)*sg**n*poly[1] + 1e-14*abs(c)*sg**n*float(abs(poly[0]).sum())
    new = lambda: [np.zeros(deg), 0.0]
    def FF(a, b, dw):
        T = new(); add(T, 1, bl(a[:, 0], b[:, 1], True, dw), 0)
        for n in range(1, N + 1):
            cs = cosl(1, n); add(T, (-1)**n*math.sqrt(n), bl(a[:, n], b[:, n - 1], cs, dw), n - 1)
            if n < N: add(T, (-1)**n*math.sqrt(n + 1), bl(a[:, n], b[:, n + 1], cs, dw), n)
        return T
    def HH(a, b, dw):
        T = new()
        for n in range(N + 1): add(T, (-1)**n, bl(a[:, n], b[:, n], cosl(-1, n), dw), n)
        return T
    one = np.zeros((n1, M)); one[0, 0] = 1
    def LL(a, dw): T = new(); add(T, 1, bl(one, a, True, dw), 0); return T
    lin = lambda *z: [sum(c*x[0] for c, x in z), sum(abs(c)*x[1] for c, x in z) + 1e-14*sum(abs(c)*float(abs(x[0]).sum()) for c, x in z)]
    def mul(x, y): a, b = float(abs(x[0]).sum()), float(abs(y[0]).sum()); return [np.convolve(x[0], y[0]), x[1]*b + a*y[1] + x[1]*y[1] + 1e-13*a*b]
    F0, H0, D0, m0 = FF(A2[0], A1[0], 0), HH(A1[0], A1[0], 0), LL(A1[0][:, 1], 0), LL(A2[0][:, 0], 0)
    F1 = lin((1, FF(A2[1], A1[0], 0)), (1, FF(A2[0], A1[1], 0)), (-al, FF(A2[0], A1[0], 1))); H1 = lin((2, HH(A1[1], A1[0], 0)), (-al, HH(A1[0], A1[0], 1)))
    D1 = lin((1, LL(A1[1][:, 1], 0)), (-al, LL(A1[0][:, 1], 1))); m1 = lin((1, LL(A2[1][:, 0], 0)), (-al, LL(A2[0][:, 0], 1)))
    big = lambda x: [np.pad(x[0], (0, 2*deg - 1 - len(x[0]))), x[1]]
    L0 = lin((1, big(F0)), (-1, mul(m0, D0)), (1, mul(D0, H0))); L1 = lin((1, big(F1)), (-1, mul(m1, D0)), (-1, mul(m0, D1)), (1, mul(D1, H0)), (1, mul(D0, H1)))
    # norms: triples (u^0, u^1, u^>=2), weights s0^n for the levels.  nrm of an array (levels, modes)
    nr = lambda x: math.sqrt(e0*float((x*x).sum()))*(1 + 1e-9); wt = s0**np.arange(N2 + 1.0)
    def tri(P, fn): v = [sum(nr(fn(P[i, j])) for i in range(n1)) for j in range(n2)]; return (v[0], v[1], sum(v[2:]))
    lev = lambda n: (lambda x: x[n]); hi = lambda x: x[1:]*(s0**np.arange(N))[:, None]                    # hi: (1-Pi)p / s
    vhi = lambda x: Vm(abs(x), 1, sg)[1:]*(s0**(np.arange(1, N2 + 1) - 1.0))[:, None]                      # (1-Pi) v p, using |.|
    vp2 = lambda x: (lambda y: Vm(abs(y), 1, sg)[1:]*(s0**(np.arange(1, N2 + 1) - 1.0))[:, None]/s0)(np.vstack([0*x[:1], x[1:]]))   # (1-Pi) v (1-Pi) p2 / s
    f1, p1, v1 = tri(P1, lev(1)), tri(P1, lambda x: x*wt[:N + 1, None]), tri(P1, vhi); q0, q1, qh, qv = tri(P2, lev(0)), tri(P2, lev(1)), tri(P2, hi), tri(P2, vp2); on = (1.0, 0.0, 0.0)
    rem = lambda x, y: e2*x[0]*y[0] + em*(x[1]*y[0] + x[0]*y[1]) + ea*ea*(x[1]*y[1] + x[2]*sum(y) + (x[0] + x[1])*y[2]); SS = lambda T: float(abs(T[0]).sum()) + T[1]
    rF = rem(q0, f1) + rem(qh, v1); rH, rD, rm = rem(p1, p1), rem(on, f1), rem(on, q0); fD, fm, fH, d0, mm, hh = SS(D1), SS(m1), SS(H1), SS(D0), SS(m0), SS(H0)
    var = rF + fm*fD + rm*(d0 + fD + rD) + (mm + fm)*rD + fD*fH + rD*(hh + fH + rH) + (d0 + fD)*rH
    N_ = lambda x: ea*sum(x); Am = Ac + al; ka = math.exp(Am)*(1 + 1e-12); c1s = 2*(1 + Am*ka**2)/G0**2 + ka**2          # c1^2/g^2 at g = G0 (largest)
    t = math.sqrt(1/G0**2 + c1s); Gg = ((t + math.sqrt(t*t + 4*ka/G0))/2)**2*(1 + 1e-10); hb = ka/G0 + math.sqrt(c1s); ga_ = math.sqrt(Gg)     # Gam/g, hb = kap + c1/g
    hb = ka + math.sqrt(c1s)
    a1 = W1 + ga_*R01; b1 = hb*W1 + Gg*R01; Hh = R02 + 3*a1; a2 = W2 + b1 + ga_*Hh; b2 = hb*(W2 + b1) + Gg*Hh; E1 = a1*s0 + b1       # a1, a2 are g*||d_v e||
    err = b2*N_(f1) + a2*N_(v1) + N_(q0)*a1 + N_(q1)*b1 + N_(qv)*a1*s0 + a2*b1 + (b2 + a2*s0)*3*a1 + a1*(N_(p1) + E1)**2 + N_(f1)*(2*N_(p1)*E1 + E1**2)
    m = 2000; w = 1/m; tt = -1 + (2*np.arange(m) + 1)*w; lo = np.inf; v0 = pc.polyval(tt, L0[0])
    for sgn in (1, -1): q = L0[0] + sgn*L1[0]; k = np.arange(len(q)); lo = min(lo, float((pc.polyval(tt, q) - w*abs(pc.polyval(tt, pc.polyder(q)))).min()) - .5*w*w*1.01*float((k*(k - 1)*abs(q)).sum()))
    alg = L0[1] + L1[1]; lo = lo - err*(1 + 1e-9) - var*(1 + 1e-9) - alg*1.01 - 1e-12*(SS(L0) + SS(L1))
    out = dict(A=Ac, al=al, G0=G0, K=K, N=N, J=J, JA=JA, W1=W1, R01=R01, W2=W2, R02=R02, err=err, var=var, alg=alg, ginf=float(pc.polyval(-1.0, L0[0])), gG0=float(pc.polyval(1.0, L0[0])), gD_G0=float(pc.polyval(1.0, D0[0])), minval=float(v0.min()), minlo=lo, sec=time.time() - t0)
    if verbose: print('  '.join(f'{k}={v:.6g}' for k, v in out.items()), 'CERTIFIED' if lo > 0 else 'FAIL', flush=True)
    return out
if __name__ == '__main__': a = sys.argv; certify(*map(float, a[1:4]), *map(int, a[4:8]))
