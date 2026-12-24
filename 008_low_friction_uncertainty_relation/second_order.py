"""Long times, weak drive f: Q/2 = 1 + c1 f + c2 f^2 + ...  The fluctuation theorem forces c1 = 0 (w = 1).  Can c2 be negative?
If so the first-power bound fails at small finite drive.  Only two linear solves per point, so the search is fast.
usage: second_order.py test | second_order.py SEED SECONDS
"""
import sys, time, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.optimize import minimize
from drive import shift
class Ring:                                              # structure that does not depend on the parameters
    def __init__(s, Nx, K):
        s.k = np.arange(-Nx, Nx + 1); s.nk = s.k.size; s.K = K; s.z = Nx; s.N = s.nk * K
        j = np.arange(1, K); s.up = sp.diags(np.sqrt(j), -1, shape=(K, K)).tocsr(); s.dn = s.up.T.tocsr()
        dx = sp.diags(1j * s.k); I = sp.eye(s.nk)
        s.fr = sp.kron(sp.diags(np.arange(K) * 1.), I).tocsc(); s.tr = (sp.kron(s.up, dx) + sp.kron(s.dn, dx)).tocsc()
        s.fix = sp.csc_matrix(([1.], ([s.z], [s.z])), (s.N, s.N))
    def poly(s, c0, modes):                              # c0 + sum c cos + s sin, as a matrix on Fourier modes
        M = c0 * sp.eye(s.nk, dtype=complex)
        for m, (c, d) in enumerate(modes, 1): M = M + (c / 2 + d / 2j) * shift(s.nk, m) + (c / 2 - d / 2j) * shift(s.nk, -m)
        return M
    def half_q(s, V, w, f, g):                           # lim sigma Var/(2 J^2 t)
        F = s.poly(f, [(-m * b, m * a) for m, (a, b) in enumerate(V, 1)])                                       # -V' of a cos mx + b sin mx
        lu = splu((-g * s.fr - s.tr + sp.kron(s.up, F) - s.fix).tocsc()); one = np.zeros(s.N, complex); one[s.z] = -1
        p = lu.solve(one); p /= p[s.z]; U = sp.kron(s.up + s.dn, s.poly(1., w)).tocsr()
        q = U @ p; mean = q[s.z].real; J = p[s.nk + s.z].real; q -= mean * p; a = lu.solve(-q); a -= a[s.z] * p
        P = np.abs(p.reshape(s.K, s.nk)); A = np.abs(a.reshape(s.K, s.nk))
        bad = max(P[-2:].max() / P.max(), P[:, [0, -1]].max() / P.max(), A[-2:].max() / A.max(), A[:, [0, -1]].max() / A.max())
        return f * J * (U @ a)[s.z].real / mean ** 2, bad, J
def c12(R, V, w, f, g):
    a, b1, J = R.half_q(V, w, f, g); b, b2, _ = R.half_q(V, w, -f, g); return (a - b) / (2 * f), (a + b - 2) / (2 * f * f), max(b1, b2), J / f
def dec(z):
    return 2.5 * np.tanh(z[:6]).reshape(3, 2) / np.array([[1.], [1.5], [3.]]), 1.5 * np.tanh(z[6:10]).reshape(2, 2), np.exp(np.clip(z[10], -1.8, 1.6))
if __name__ == '__main__':
    if sys.argv[1] == 'test':
        V = [(1., .4), (-1.2, .9)]; w = [(.5, .3)]
        for Nx, K in ((14, 40), (20, 60)):
            R = Ring(Nx, K); t = time.time(); print('grid', Nx, K, 'half Q at f=.8 g=.5:', R.half_q(V, w, .8, .5)[:2], '(drive.py: 5.98749)', 'seconds %.3f' % (time.time() - t))
        for f in (.04, .02, .01): print('f', f, 'c1, c2, unresolved, D (w=1):', c12(R, V, [], f, .5), ' with w:', c12(R, V, w, f, .5)[:2])
        print('free:', c12(R, [], [], .02, .5)[:2]); sys.exit()
    rng = np.random.default_rng(int(sys.argv[1])); end = time.time() + float(sys.argv[2]); R = Ring(13, 36); ne = 0; best = (9e9, None); mins = []
    def fun(z):
        global ne
        ne += 1; V, w, g = dec(z)
        c1, c2, bad, D = c12(R, V, w, .02 * g, g)
        return 1e6 if bad > 1e-5 or not np.isfinite(c2) else np.arcsinh(1e3 * c2 * g * g)      # sign-preserving; c2 g^2 is the coefficient of (f/g)^2
    while time.time() < end:
        z = rng.normal(size=11)
        if fun(z) > 1e5: continue
        def stop(*_):
            if time.time() > end: raise StopIteration
        o = minimize(fun, z, method='Nelder-Mead', options=dict(maxfev=700, adaptive=True), callback=stop); v = np.sinh(o.fun) / 1e3; mins.append(float('%.3g' % v))
        if v < best[0]: best = (v, o.x)
    V, w, g = dec(best[1]); F = c12(Ring(20, 56), V, w, .02 * g, g)
    print('seed', sys.argv[1], 'evals', ne, 'min c2 g^2 %.4g' % best[0], 'fine %.4g' % (F[1] * g * g), 'unresolved %.1g' % F[2], 'g %.3f' % g, 'V', V.round(3).tolist(), 'w', w.round(3).tolist(), 'all', sorted(mins))
