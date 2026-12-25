# 016 middle interval. Certified lower bound of l4(g) for all g in [gc(1-rho), gc(1+rho)], V = cos x, m = T = 1.
# usage: middle.py gc rho K N J     (AI-generated, Claude Opus 5.6)
# Rigour: residuals and inner products are evaluated in IEEE double with a priori rounding bounds (standard model, gamma_k), derivation in MIDDLE.md
import os, sys, time, math, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
from flint import arb, ctx
ctx.prec = 200
THOMAS = os.environ.get('THOMAS') == '1'
U = 2.0**-53
def gam(k): return 1.01*k*U                       # >= k u/(1 - k u) for the k used here
UP = 1 + 1e-12                                    # inflation used when bounds themselves are combined in double

def bessel(M):                                    # B_j = <cos j x> under exp(-cos x)dx = (-1)^j I_j(1)/I_0(1): doubles and abs. error bound
    i0 = arb(1).bessel_i(arb(0)); B = np.zeros(M); err = 0.0
    for j in range(M):
        b = arb(1).bessel_i(arb(j))/i0*(-1)**j; B[j] = float(b.mid()); err = max(err, float(abs(b - arb(B[j])).upper()))
    return B, err*1.01 + 1e-300

class Sector:
    """level n, mode m. kind(n) = 'c' or 's'; parity +1 (even under (x,v)->(-x,-v)): even n cos, odd n sin; parity -1: reversed."""
    def __init__(s, par, K, N): s.par, s.K, s.N = par, K, N; s.M = K + 1; s.size = (N + 1)*(K + 1)
    def cos(s, n): return (n % 2 == 0) == (s.par > 0)

def ops(par, K, N, K2, N2):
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
        D = sp.coo_matrix((d, (r, c)), (M2, M)); Q = sp.coo_matrix((d2, (r2, c2)), (M2, M)); return D.tocsr(), (D + Q).tocsr()
    Bc, Bs = blk(True), blk(False); n = np.arange(N + 1)
    par_even = np.array([src.cos(i) for i in n])
    A = 0
    for flag, (D, DQ) in ((True, Bc), (False, Bs)):
        sel = (par_even == flag).astype(float)
        up = sp.coo_matrix((np.sqrt(n + 1.0)*sel, (n + 1, n)), (N2 + 1, N + 1))       # level n -> n+1 : sqrt(n+1) d_x
        dn = sp.coo_matrix((np.sqrt(n[1:]*1.0)*sel[1:], (n[1:] - 1, n[1:])), (N2 + 1, N + 1))  # level n -> n-1 : sqrt(n) (d_x + sin x)
        A = A + sp.kron(up, D) + sp.kron(dn, DQ)
    A = sp.csr_matrix(A); A.eliminate_zeros()
    Nn = sp.kron(sp.coo_matrix((n*1.0, (n, n)), (N2 + 1, N + 1)), sp.eye(M2, M)).tocsr()
    vm = sp.kron(sp.coo_matrix((np.sqrt(n + 1.0), (n + 1, n)), (N2 + 1, N + 1)) + sp.coo_matrix((np.sqrt(n[1:]*1.0), (n[1:] - 1, n[1:])), (N2 + 1, N + 1)), sp.eye(M2, M)).tocsr()
    return A, Nn, vm

def embed(x, K, N, K2, N2): y = np.zeros((N2 + 1, K2 + 1)); y[:N + 1, :K + 1] = x.reshape(N + 1, K + 1); return y

def gram_mats(B, K):
    m = np.arange(K + 1); a = B[np.abs(m[:, None] - m[None])]; b = B[m[:, None] + m[None]]
    C = .5*(a + b); S = .5*(a - b); S[0] = 0; S[:, 0] = 0; return C, S

class Ip:                                         # certified inner products in L2(mu) of arrays (levels, modes) of given parity
    def __init__(s, K, N): s.B, s.berr = bessel(2*K + 3); s.C, s.S = gram_mats(s.B, K); s.K, s.N = K, N; s.e = float((arb(1).exp()/arb(1).bessel_i(arb(0))).upper())*UP
    def apply(s, y, par):
        z = np.empty_like(y); ev = slice(0, None, 2); od = slice(1, None, 2)
        z[ev] = y[ev] @ (s.C if par > 0 else s.S); z[od] = y[od] @ (s.S if par > 0 else s.C); return z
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

def certify(gc, rho, K, N, J, verbose=True):
    t0 = time.time(); K2, N2 = K + 2, N + 2; h = rho*gc
    A1, N1, V1 = ops(-1, K, N, K2, N2); A2, N2m, V2 = ops(+1, K, N, K2, N2); aA1, aA2 = abs(A1), abs(A2)
    M, M2 = K + 1, K2 + 1
    idx2 = (np.arange(N + 1)[:, None]*M2 + np.arange(M)[None]).ravel()          # positions of the small space inside the big one
    lev = np.repeat(np.arange(N + 1), M); mod = np.tile(np.arange(M), N + 1)
    def lu(par, A, Nn):
        T = (-(A) + gc*Nn).tocsr()[idx2].tocsc(); cosf = (lev % 2 == 0) == (par > 0)
        keep = cosf | (mod > 0)
        if par > 0: keep = keep & ~((lev == 0) & (mod == 0))                     # pin the constant
        if THOMAS:
            import thomas
            X = thomas.factor(M, N, gc, par); kk = keep.astype(float)
            def solve(b):
                b = b*kk; x = thomas.solve(X, b.reshape(N + 1, M), par).ravel()*kk
                for _ in range(3): x = x + thomas.solve(X, ((b - T @ x)*kk).reshape(N + 1, M), par).ravel()*kk
                return x
            return solve
        k = np.where(keep)[0]; L = splu(T[k][:, k].tocsc(), permc_spec='COLAMD'); 
        def solve(b):
            x = np.zeros(len(lev)); y = L.solve(b[k]); y = y + L.solve(b[k] - T[k][:, k] @ y); x[k] = y; return x
        return solve
    s1 = lu(-1, A1, N1); s2 = lu(+1, A2, N2m); ip = Ip(K2, N2)
    big = lambda x: embed(x, K, N, K2, N2)
    vv = np.zeros((N2 + 1, M2)); vv[1, 0] = 1.0                                 # the function v
    nr = ip.nrm; nrb = lambda r, b: nr(np.abs(r) + b)
    P1, P2, D, eD, m2, em2 = [], [], [], [], [], []; R1 = R2 = 0.0; zero = np.zeros(len(lev))
    for j in range(J + 2):                                                       # j = J+1: only the left-over residual
        prev = P1[j - 1] if j else zero; src = vv.ravel() if j == 0 else np.zeros(vv.size)
        x = s1((src - h*(N1 @ prev))[idx2]) if j <= J else zero                  # -L_c P_j = v delta_j0 + h S P_{j-1},  S = -Nn
        r, b = lin([(1.0, A1, aA1), (-gc, N1, N1), (-h, N1, N1)], [x, x, prev], (src, 0.0)); R1 += nrb(r.reshape(vv.shape), b.reshape(vv.shape))
        if j <= J: P1.append(x)
    VP1 = []; eV = []
    for x in P1: r, b = lin([(1.0, V1, V1)], [x]); VP1.append(r.reshape(vv.shape)); eV.append(b.reshape(vv.shape))
    one = np.zeros_like(vv); one[0, 0] = 1.0
    for j in range(J + 1):
        d, e = ip(vv, big(P1[j]), -1); D.append(d); eD.append(e)
    for j in range(J + 2):
        prev = P2[j - 1] if j else zero
        src = (VP1[j] - D[j]*one) if j <= J else np.zeros_like(vv); se = (eV[j] + (eD[j] + U*abs(D[j]))*one) if j <= J else 0*vv
        x = s2((src.ravel() - h*(N2m @ prev))[idx2]) if j <= J else zero
        r, b = lin([(1.0, A2, aA2), (-gc, N2m, N2m), (-h, N2m, N2m)], [x, x, prev], (src.ravel(), se.ravel())); R2 += nrb(r.reshape(vv.shape), b.reshape(vv.shape))
        if j <= J: P2.append(x); d, e = ip(one, big(x), +1); m2.append(d); em2.append(e)
    # polynomials in t in [-1,1], g = gc + h t
    sgn = np.where(np.arange(N2 + 1) % 2 == 0, 1.0, -1.0)[:, None]               # R on level n
    q1 = [big(x) for x in P1]; q2 = [big(x) for x in P2]; n = J + 1
    F = np.zeros(2*n - 1); eF = np.zeros(2*n - 1); H = np.zeros(2*n - 1); eH = np.zeros(2*n - 1)
    W = [ip.apply(sgn*x, +1) for x in q2]; Y = [ip.apply(sgn*x, -1) for x in q1]
    l1 = lambda x: np.abs(x).sum(1); a2 = [l1(x) for x in q2]; aV = [l1(x) for x in VP1]; aE = [l1(x) for x in eV]; a1 = [l1(x) for x in q1]
    ge = (gam((N2 + 1)*(K2 + 2) + 20) + 4*U + ip.berr)*UP
    for i in range(n):
        for k in range(n):
            F[i + k] += float(np.sum(W[i]*VP1[k])); eF[i + k] += ge*float(a2[i] @ aV[k]) + 1.01*float(a2[i] @ aE[k])
            H[i + k] += float(np.sum(Y[i]*q1[k])); eH[i + k] += ge*float(a1[i] @ a1[k])
    D, eD, m2, em2 = map(np.array, (D, eD, m2, em2))
    F = F - np.pad(np.convolve(m2, D), (0, 0)); eF = eF + np.convolve(np.abs(m2) + em2, np.abs(D) + eD) - np.convolve(np.abs(m2), np.abs(D)) + 1e-14*np.convolve(np.abs(m2), np.abs(D))
    l4 = np.zeros(3*n - 2); el = np.zeros(3*n - 2); l4[:2*n - 1] = F; el[:2*n - 1] = eF + 1e-14*np.abs(F)
    l4 += np.convolve(D, H); el += np.convolve(np.abs(D) + eD, np.abs(H) + eH) - np.convolve(np.abs(D), np.abs(H)) + 1e-13*np.convolve(np.abs(D), np.abs(H))
    Dsup = float(np.sum(np.abs(D) + eD)); alg = float(el.sum())*UP + 1e-12*float(np.abs(l4).sum())
    # a priori resolvent bound, worst g of the cell
    ga, gb = (gc - h)*(1 - 1e-12), (gc + h)*(1 + 1e-12); Ki = math.exp(2.0)*(1 + 1e-12)     # 1/K <= e^2 (Holley-Stroock)
    c1 = 2*(1 + Ki) + gb*gb*Ki; s = math.sqrt((1 + c1)/ga); c2 = math.sqrt(Ki)
    Gam = ((s + math.sqrt(s*s + 4*c2))/2)**2*(1 + 1e-10)
    n1 = sum(nr(x) for x in q1); n2 = sum(nr(x) for x in q2); nv = sum(nr(x) + nr(y) for x, y in zip(VP1, eV))
    E1 = Gam*R1; dE1 = math.sqrt(R1*E1/ga); vE1 = 2*dE1 + E1; E2 = Gam*(R2 + vE1)
    err = n2*vE1 + E2*(nv + vE1) + E1*(n1 + E1)**2 + Dsup*(2*n1*E1 + E1**2)
    err = err*(1 + 1e-10) + alg
    # lower bound of the polynomial: subdivide, value at centre minus sup of derivative times half width
    pc = np.polynomial.polynomial; der = float(np.sum(np.arange(len(l4))*np.abs(l4))); m = 4000; w = 1.0/m; tt = -1 + (2*np.arange(m) + 1)*w
    d1 = pc.polyder(l4); d2sup = float(np.sum(np.arange(len(l4))*(np.arange(len(l4)) - 1)*np.abs(l4)))
    lo = pc.polyval(tt, l4) - w*np.abs(pc.polyval(tt, d1)) - .5*w*w*d2sup*1.01 - err
    gg = gc + h*tt; i = int(np.argmin(lo)); D0 = pc.polyval(0, D)
    out = dict(gc=gc, ga=gc - h, gb=gc + h, K=K, N=N, J=J, R1=R1, R2=R2, Gam=Gam, err=err, alg=alg, minlo=float(lo.min()), ming3=float((lo*(gg - h*w)**3).min()), gD=gc*D0, g3l4=gc**3*float(l4[0]), sec=time.time() - t0)
    if verbose: print('  '.join(f'{k}={v:.6g}' for k, v in out.items()), 'CERTIFIED' if lo.min() > 0 else 'FAIL', flush=True)
    return out
if __name__ == '__main__':
    a = sys.argv; certify(float(a[1]), float(a[2]), int(a[3]), int(a[4]), int(a[5]))
