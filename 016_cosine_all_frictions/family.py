# 016 middle interval. Certified lower bound of l4(g) for all g in [gc(1-rho), gc(1+rho)], V = A cos x for ALL A in [Ac - al, Ac + al] at once, m = T = 1.
# usage: family.py Ac al gc rho K N J JA     (AI-generated, Claude Opus 5.6)
# Rigour: residuals and inner products are evaluated in IEEE double with a priori rounding bounds (standard model, gamma_k), derivation in MIDDLE.md and FAMILY.md
import os, sys, time, math, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
from flint import arb, ctx
ctx.prec = 200
THOMAS = os.environ.get('THOMAS') == '1'
U = 2.0**-53
def gam(k): return 1.01*k*U                       # >= k u/(1 - k u) for the k used here
UP = 1 + 1e-12                                    # inflation used when bounds themselves are combined in double

def bessel(M, Ac):                                    # B_j = <cos j x> under exp(-A cos x)dx = (-1)^j I_j(A)/I_0(A): doubles and abs. error bound
    i0 = arb(Ac).bessel_i(arb(0)); B = np.zeros(M); err = 0.0
    for j in range(M):
        b = arb(Ac).bessel_i(arb(j))/i0*(-1)**j; B[j] = float(b.mid()); err = max(err, float(abs(b - arb(B[j])).upper()))
    return B, err*1.01 + 1e-300

class Sector:
    """level n, mode m. kind(n) = 'c' or 's'; parity +1 (even under (x,v)->(-x,-v)): even n cos, odd n sin; parity -1: reversed."""
    def __init__(s, par, K, N): s.par, s.K, s.N = par, K, N; s.M = K + 1; s.size = (N + 1)*(K + 1)
    def cos(s, n): return (n % 2 == 0) == (s.par > 0)

def ops(par, K, N, K2, N2, Ac):
    """sparse matrices from the (K,N) space to the (K2,N2) space of the SAME parity: A (Hamiltonian part) and Snum (= -d_vv + v d_v = number operator)."""
    src = Sector(par, K, N); M, M2 = K + 1, K2 + 1
    m = np.arange(M)
    def blk(cosin):                               # returns (dx, dx + sin x) blocks acting on a cos (or sin) series
        r, c, d = [], [], []; r2, c2, d2 = [], [], []
        if cosin:                                 # cos m -> -m sin m ;  sin x cos m x = (sin(m+1)x - sin(m-1)x)/2
            for k in range(M):
                if k: r.append(k); c.append(k); d.append(-float(k))
                if k == 0: r2 += [1]; c2 += [0]; d2 += [1.0]
                else:
                    r2.append(k + 1); c2.append(k); d2.append(.5)
                    if k > 1: r2.append(k - 1); c2.append(k); d2.append(-.5)
        else:                                     # sin m -> m cos m ;  sin x sin m x = (cos(m-1)x - cos(m+1)x)/2 ; mode 0 of a sine series is absent
            for k in range(1, M):
                r.append(k); c.append(k); d.append(float(k))
                r2 += [k - 1, k + 1]; c2 += [k, k]; d2 += [.5, -.5]
        D = sp.coo_matrix((d, (r, c)), (M2, M)); Q = sp.coo_matrix((d2, (r2, c2)), (M2, M)); return D.tocsr(), (D + Ac*Q).tocsr(), Q.tocsr()
    Bc, Bs = blk(True), blk(False); n = np.arange(N + 1)
    par_even = np.array([src.cos(i) for i in n])
    A = 0; B = 0
    for flag, (D, DQ, Q) in ((True, Bc), (False, Bs)):
        sel = (par_even == flag).astype(float)
        up = sp.coo_matrix((np.sqrt(n + 1.0)*sel, (n + 1, n)), (N2 + 1, N + 1))       # level n -> n+1 : sqrt(n+1) d_x
        dn = sp.coo_matrix((np.sqrt(n[1:]*1.0)*sel[1:], (n[1:] - 1, n[1:])), (N2 + 1, N + 1))  # level n -> n-1 : sqrt(n) (d_x + sin x)
        A = A + sp.kron(up, D) + sp.kron(dn, DQ); B = B + sp.kron(dn, Q)
    A = sp.csr_matrix(A); A.eliminate_zeros()
    Nn = sp.kron(sp.coo_matrix((n*1.0, (n, n)), (N2 + 1, N + 1)), sp.eye(M2, M)).tocsr()
    vm = sp.kron(sp.coo_matrix((np.sqrt(n + 1.0), (n + 1, n)), (N2 + 1, N + 1)) + sp.coo_matrix((np.sqrt(n[1:]*1.0), (n[1:] - 1, n[1:])), (N2 + 1, N + 1)), sp.eye(M2, M)).tocsr()
    B = sp.csr_matrix(B); return A, Nn, vm, B

def embed(x, K, N, K2, N2): y = np.zeros((N2 + 1, K2 + 1)); y[:N + 1, :K + 1] = x.reshape(N + 1, K + 1); return y

def gram_mats(B, K):
    m = np.arange(K + 1); a = B[np.abs(m[:, None] - m[None])]; b = B[m[:, None] + m[None]]
    C = .5*(a + b); S = .5*(a - b); S[0] = 0; S[:, 0] = 0; return C, S

class Ip:                                         # certified inner products in L2(mu) of arrays (levels, modes) of given parity
    def __init__(s, K, N, Ac): s.B, s.berr = bessel(2*K + 7, Ac); c, q = gram_mats(s.B, K + 1); s.C, s.S = c[:K + 1, :K + 1], q[:K + 1, :K + 1]; f = np.abs(np.arange(K + 1) - 1); s.Cx = .5*(c[1:K + 2, :K + 1] + c[f, :K + 1]); s.Sx = .5*(q[1:K + 2, :K + 1] + q[f, :K + 1]); s.Sx[0] = 0; s.cbar = s.B[1]; s.K, s.N = K, N; s.e = float((arb(Ac).exp()/arb(Ac).bessel_i(arb(0))).upper())*UP
    def apply(s, y, par):
        z = np.empty_like(y); ev = slice(0, None, 2); od = slice(1, None, 2)
        z[ev] = y[ev] @ (s.C if par > 0 else s.S); z[od] = y[od] @ (s.S if par > 0 else s.C); return z
    def applyx(s, y, par):                        # weight derivative: multiplication by (cos x - <cos x>)
        z = np.empty_like(y); ev = slice(0, None, 2); od = slice(1, None, 2); C, S = s.Cx - s.cbar*s.C, s.Sx - s.cbar*s.S
        z[ev] = y[ev] @ (C if par > 0 else S); z[od] = y[od] @ (S if par > 0 else C); return z
    def __call__(s, x, y, par):                   # value, error bound.  |error| <= (gamma + matrix error) * sum_n |x_n|_1 |y_n|_1
        val = float(np.sum(x*s.apply(y, par))); l1 = float(np.sum(np.abs(x).sum(1)*np.abs(y).sum(1)))
        return val, (gam(s.K + s.N*s.K + 10)*1.0 + 4*U + s.berr)*l1*UP
    def nrm(s, x): return math.sqrt(s.e*float(np.sum(x*x)))*(1 + 1e-9)      # ||f||^2 <= max density e/I0 * (1/2pi) int |f|^2 <= e/I0 * sum c^2

def lin(Ms, xs, extra=None):
    """sum_i Ms[i] @ xs[i] + extra, with a componentwise rounding bound"""
    r = np.zeros(Ms[0][1].shape[0]); b = np.zeros_like(r)
    for c, M in Ms and [(m[0], m[1]) for m in Ms] or []: pass
    for (c, M, Ma), x in zip(Ms, xs): r = r + c*(M @ x); b = b + abs(c)*(Ma @ np.abs(x))
    if extra is not None: r = r + extra[0]; b = b + np.abs(extra[0]) ; b = b + extra[1]/gam(24)
    return r, gam(24)*b*UP                        # at most 6 entries per row, entries with relative error 2u, 3 matrices, final sums: < 24 roundings

def certify(Ac, al, gc, rho, K, N, J, JA, verbose=True):
    if not (0 <= Ac - al and al > 0 and gc > 0 and 0 < rho < 1): raise ValueError('needs Ac >= al > 0, gc > 0, 0 < rho < 1')
    t0 = time.time(); K2, N2 = K + 2, N + 2; h = rho*gc; M, M2 = K + 1, K2 + 1; n = J + 1; na = JA + 1
    A1, N1, V1, B1 = ops(-1, K, N, K2, N2, Ac); A2, N2m, V2, B2 = ops(+1, K, N, K2, N2, Ac); aA1, aA2, aB1, aB2 = abs(A1), abs(A2), abs(B1), abs(B2)
    idx2 = (np.arange(N + 1)[:, None]*M2 + np.arange(M)[None]).ravel(); lev = np.repeat(np.arange(N + 1), M); mod = np.tile(np.arange(M), N + 1)
    def lu(par, A, Nn):
        T = (-(A) + gc*Nn).tocsr()[idx2].tocsc(); cosf = (lev % 2 == 0) == (par > 0); keep = cosf | (mod > 0)
        if par > 0: keep = keep & ~((lev == 0) & (mod == 0))
        
        if THOMAS:                                # block elimination in the Hermite level, much faster for many levels; only the residual matters for the proof
            import thomas_A as th
            X = th.factor(M, N, gc, par, Ac); kk = keep.astype(float)
            def solve(b):
                b = b*kk; x = th.solve(X, b.reshape(N + 1, M), par, Ac).ravel()*kk; return x + th.solve(X, ((b - T @ x)*kk).reshape(N + 1, M), par, Ac).ravel()*kk
            return solve
        k = np.where(keep)[0]; Tk = T[k][:, k].tocsc(); L = splu(Tk, permc_spec='COLAMD')
        def solve(b):
            x = np.zeros(len(lev)); y = L.solve(b[k]); y = y + L.solve(b[k] - Tk @ y); x[k] = y; return x
        return solve
    s1 = lu(-1, A1, N1); s2 = lu(+1, A2, N2m); ip = Ip(K2, N2, Ac); sh = (N2 + 1, M2); zero = np.zeros(len(lev))
    nr = ip.nrm; nrb = lambda r, b: nr(np.abs(r).reshape(sh) + b.reshape(sh)); v0 = np.zeros(sh); v0[1, 0] = 1.0; v0 = v0.ravel()
    P1, P2, D = {}, {}, {}; VP1, eV = {}, {}; R1 = R2 = 0.0; get = lambda P, i, j: P.get((i, j), zero)
    for j in range(na + 1):                       # powers of u (amplitude), then of t (friction); index = J+1 or JA+1: only left-over residuals
        for i in range(n + 1):
            inn = i <= J and j <= JA; src = v0 if (i, j) == (0, 0) else np.zeros_like(v0); pi, pj = get(P1, i - 1, j), get(P1, i, j - 1)
            if not inn and not pi.any() and not pj.any(): continue
            x = s1((src - h*(N1 @ pi) + al*(B1 @ pj))[idx2]) if inn else zero
            r, b = lin([(1.0, A1, aA1), (-gc, N1, N1), (-h, N1, N1), (al, B1, aB1)], [x, x, pi, pj], (src, 0.0)); R1 += nrb(r, b)
            if inn: P1[i, j] = x; r, b = lin([(1.0, V1, V1)], [x]); VP1[i, j] = r; eV[i, j] = b
    for j in range(na + 1):
        for i in range(n + 1):
            inn = i <= J and j <= JA; pi, pj = get(P2, i - 1, j), get(P2, i, j - 1)
            if not inn and not pi.any() and not pj.any(): continue
            src = VP1[i, j] if inn else np.zeros_like(v0); se = eV[i, j] if inn else np.zeros_like(v0)
            x = s2((src - h*(N2m @ pi) + al*(B2 @ pj))[idx2]) if inn else zero
            r, b = lin([(1.0, A2, aA2), (-gc, N2m, N2m), (-h, N2m, N2m), (al, B2, aB2)], [x, x, pi, pj], (src, se))
            r[0] = 0.0; R2 += nrb(r, b)           # the constant d_ij is DEFINED as the (0,0) coefficient, so that entry of the residual vanishes (only its rounding bound stays)
            if inn: P2[i, j] = x
    big = lambda x: embed(x, K, N, K2, N2); sgn = np.where(np.arange(N2 + 1) % 2 == 0, 1.0, -1.0)[:, None]; one = np.zeros(sh); one[0, 0] = 1.0; vv = v0.reshape(sh)
    q1 = [big(P1[i, 0]) for i in range(n)]; q2 = [big(P2[i, 0]) for i in range(n)]; vp = [VP1[i, 0].reshape(sh) for i in range(n)]; ev = [eV[i, 0].reshape(sh) for i in range(n)]
    q1b = [big(P1[i, 1]) for i in range(n)]; q2b = [big(P2[i, 1]) for i in range(n)]; vpb = [VP1[i, 1].reshape(sh) for i in range(n)]
    ge = 4*(gam((N2 + 1)*(K2 + 2) + 20) + 8*U + ip.berr)*UP; cv = np.convolve; ab = np.abs; l1 = lambda x: ab(x).sum(1)
    def bil(xs, ys, par, dw=False):               # coefficients in t of <x(t), y(t)>, or of <x y (cos x - <cos x>)>, and rounding bounds
        w = [(ip.applyx if dw else ip.apply)(x, par) for x in xs]; ax, ay = [l1(x) for x in xs], [l1(y) for y in ys]; r = np.zeros(len(xs) + len(ys) - 1); e = np.zeros_like(r)
        for i in range(len(xs)):
            for k in range(len(ys)): r[i + k] += float(np.sum(w[i]*ys[k])); e[i + k] += ge*float(ax[i] @ ay[k])
        return r, e*UP
    sq1, sq2, sq1b, sq2b = [[sgn*x for x in L] for L in (q1, q2, q1b, q2b)]
    def pm(*T): return sum(c*x[0] for c, x in T), sum(ab(c)*x[1] for c, x in T)*UP + 1e-14*sum(ab(c)*ab(x[0]) for c, x in T)
    def mul(x, y): return cv(x[0], y[0]), (cv(ab(x[0]) + x[1], ab(y[0]) + y[1]) - cv(ab(x[0]), ab(y[0])))*UP + 1e-13*cv(ab(x[0]), ab(y[0]))
    D = bil([vv], q1, -1); m2 = bil([one], q2, 1); F = bil(sq2, vp, 1); H = bil(sq1, q1, -1); al_ = al
    D_1 = pm((1, bil([vv], q1b, -1)), (-al, bil([vv], q1, -1, True))); m_1 = pm((1, bil([one], q2b, 1)), (-al, bil([one], q2, 1, True)))
    F_1 = pm((1, bil(sq2b, vp, 1)), (1, bil(sq2, vpb, 1)), (-al, bil(sq2, vp, 1, True))); H_1 = pm((2, bil(sq1b, q1, -1)), (-al, bil(sq1, q1, -1, True)))
    pad = lambda x, m: (np.pad(x[0], (0, m - len(x[0]))), np.pad(x[1], (0, m - len(x[1])))); m3 = 3*n - 2
    l4, el = pm((1, pad(F, m3)), (-1, pad(mul(m2, D), m3)), (1, mul(D, H)))
    lu1, el1 = pm((1, pad(F_1, m3)), (-1, pad(mul(m_1, D), m3)), (-1, pad(mul(m2, D_1), m3)), (1, mul(D_1, H)), (1, mul(D, H_1)))
    evb = [eV[i, 1].reshape(sh) for i in range(n)]
    alg = float(el.sum() + el1.sum())*UP + 1e-12*float(ab(l4).sum() + ab(lu1).sum()) + 1.01*float(sum(l1(x) @ l1(y) for x in q2 for y in ev) + sum(l1(x) @ l1(y) for x in q2 for y in evb) + (1 + 4*al)*sum(l1(x) @ l1(y) for x in q2 + q2b for y in ev))
    # constants, worst case over the cell: 1/K <= exp(2A), |V''| <= A
    ga, gb = (gc - h)*(1 - 1e-12), (gc + h)*(1 + 1e-12); Am = (Ac + al)*(1 + 1e-12); Ki = math.exp(2*Am)*(1 + 1e-12)
    c1 = 2*(1 + Am*Ki) + gb*gb*Ki; s = math.sqrt((1 + c1)/ga); c2 = math.sqrt(Ki); Gam = ((s + math.sqrt(s*s + 4*c2))/2)**2*(1 + 1e-10)
    ea = math.exp(al)*(1 + 1e-12); em = math.expm1(2*al)*(1 + 1e-12); e2 = 2*al*al*math.exp(2*al)*(1 + 1e-12)   # density ratio r: |r - 1| <= em, |r - 1 - u r'(0)| <= e2
    tot = lambda P, js, f: sum(f(P[i, j]) for i in range(n) for j in js); nb = lambda x: nr(x.reshape(sh)); hi = range(2, na)
    evn = sum(nb(eV[i, j]) for i in range(n) for j in range(na)); big_nr = lambda x: nr(big(x))
    n10, a1_, b1_ = tot(P1, (0,), big_nr), tot(P1, (1,), big_nr), tot(P1, hi, big_nr); n20, a2_, b2_ = tot(P2, (0,), big_nr), tot(P2, (1,), big_nr), tot(P2, hi, big_nr)
    nv0, av_, bv_ = tot(VP1, (0,), nb) + evn, tot(VP1, (1,), nb), tot(VP1, hi, nb)
    n1, n2, nv = ea*(n10 + a1_ + b1_), ea*(n20 + a2_ + b2_), ea*(nv0 + av_ + bv_); R1 *= ea; R2 *= ea; er = ea*ea
    # remainder beyond first order in u of a bilinear form <x, y>_A with parts (x0, x1, x>=2), (y0, y1, y>=2)
    rem = lambda x, y: e2*x[0]*y[0] + em*(x[1]*y[0] + x[0]*y[1]) + er*(x[1]*y[1] + x[2]*(y[0] + y[1] + y[2]) + (x[0] + x[1])*y[2])
    fst = lambda x, y: x[1]*y[0] + x[0]*y[1] + 2*al*x[0]*y[0]                       # bound of the first-order term
    p1n, p2n, vpn, on = (n10, a1_, b1_), (n20, a2_, b2_), (nv0, av_, bv_), (1.0, 0.0, 0.0); S = lambda x: float(np.sum(ab(x[0]) + x[1]))*UP
    rD, rm, rF, rH = rem(on, p1n), rem(on, p2n), rem(p2n, vpn), rem(p1n, p1n); fD, fm, fH = S(D_1), S(m_1), S(H_1); D0, m0, H0 = S(D), S(m2), S(H)
    var = rF + (fm*fD + rm*(D0 + fD + rD) + (m0 + fm)*rD) + (fD*fH + rD*(H0 + fH + rH) + (D0 + fD)*rH); Dsup = D0 + fD + rD
    E1 = Gam*R1; dE1 = math.sqrt(R1*E1/ga); vE1 = 2*dE1 + E1; E2 = Gam*(R2 + vE1)
    err = (n2*vE1 + E2*(nv + vE1) + E1*(n1 + E1)**2 + Dsup*(2*n1*E1 + E1**2))*(1 + 1e-10) + alg
    pc = np.polynomial.polynomial; m = 4000; w = 1.0/m; tt = -1 + (2*np.arange(m) + 1)*w; lo = np.full(m, np.inf); val = pc.polyval(tt, l4)
    for sg in (1.0, -1.0):                        # linear in u: extremes at u = +-1
        q = l4 + sg*lu1; d2sup = float(np.sum(np.arange(len(q))*(np.arange(len(q)) - 1)*ab(q))); lo = np.minimum(lo, pc.polyval(tt, q) - w*ab(pc.polyval(tt, pc.polyder(q))) - .5*w*w*d2sup*1.01)
    lin1 = float(ab(pc.polyval(tt, lu1)).max()); lo = lo - err - var*(1 + 1e-10)
    out = dict(A=Ac, al=al, gc=gc, ga=gc - h, gb=gc + h, K=K, N=N, J=J, JA=JA, R1=R1, R2=R2, Gam=Gam, err=err, var=var, minval=float(val.min()), minlo=float(lo.min()), lin=lin1, g3l4=gc**3*float(l4[0]), gD=gc*float(D[0][0]), gDup=gb*float((ab(D[0]) + ab(D_1[0]))[0] + (ab(D[0]) + ab(D_1[0]))[1:].sum() + D[1].sum() + D_1[1].sum() + rD + E1)*(1 + 1e-12), sec=time.time() - t0)
    if verbose: print('  '.join(f'{k}={v:.6g}' for k, v in out.items()), 'CERTIFIED' if lo.min() > 0 else 'FAIL', flush=True)
    return out
if __name__ == '__main__':
    a = sys.argv; certify(*map(float, a[1:5]), *map(int, a[5:9]))
