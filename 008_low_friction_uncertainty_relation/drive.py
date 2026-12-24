"""Search for a violation of eq. (33) of arXiv:1912.01469 at FINITE drive (m = T = 1, ring 2 pi), any weight w(x), any time.
Density = Gaussian(v) * sum c_k(x) h_k(v), Fourier in x.  R(t) = [sigma t Var Y / <Y>^2] / [2 (1 - (1-e^{-g t})/(g t))].
usage: python drive.py test | python drive.py SEED SECONDS
"""
import sys, time, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu, expm_multiply
from scipy.optimize import minimize

def shift(nk, m):                                        # multiplication by e^{imx}
    return sp.diags(np.ones(nk - abs(m)), -m, shape=(nk, nk))
def ratios(modes, wm, f, g, ts, Nx=14, K=40):
    k = np.arange(-Nx, Nx + 1); nk = k.size; F = f * sp.eye(nk, dtype=complex); W = sp.eye(nk, dtype=complex)
    for m, (c, s) in enumerate(modes, 1):                # V = c cos mx + s sin mx, F = f - V'
        F = F - m * ((-c / 2j + s / 2) * shift(nk, m) + (c / 2j + s / 2) * shift(nk, -m))   # sign fixed 12-22; out_drive_* were run with V -> -V(-x)
    for m, (c, s) in enumerate(wm, 1):
        W = W + (c / 2 + s / 2j) * shift(nk, m) + (c / 2 - s / 2j) * shift(nk, -m)
    j = np.arange(1, K); up = sp.diags(np.sqrt(j), -1, shape=(K, K)); dn = up.T; n = sp.diags(np.arange(K) * 1.)
    dx = sp.diags(1j * k)
    A = (-g * sp.kron(n, sp.eye(nk)) - sp.kron(up, dx - F) - sp.kron(dn, dx)).tocsc(); N = nk * K; z = Nx      # index of (k=0, h_0)
    one = np.zeros(N); one[z] = 1.
    lu = splu((A - sp.csc_matrix(([1.], ([z], [z])), (N, N))).tocsc())                                         # rank-one fix of the null vector
    p = lu.solve(-one.astype(complex)); p /= p[z]
    U = sp.kron(up + dn, W).tocsr(); V1 = sp.kron(up + dn, sp.eye(nk)).tocsr()
    mean = (U @ p)[z].real; J = (V1 @ p)[z].real; sig = f * J
    q = U @ p - mean * p; a1 = lu.solve(-q); a1 -= a1[z] * p; a2 = lu.solve(-a1); a2 -= a2[z] * p
    l = lambda y: (U @ y)[z].real - mean * y[z].real; out = []; y = a2; t0 = 0.
    for t in ts:
        y = expm_multiply(A * (t - t0), y); t0 = t
        var = 2 * (t * l(a1) - l(a2) + l(y)); out.append(sig * var / (t * mean ** 2) / (2 * (1 + np.expm1(-g * t) / (g * t))))
    P = p.reshape(K, nk); return np.array(out), dict(inf=sig * l(a1) / mean ** 2, J=J, sig=sig, heat=g * (np.sqrt(2) * P[2, Nx].real), tail=np.abs(P[-2:]).max() / np.abs(P).max(), xt=np.abs(P[:, [0, -1]]).max() / np.abs(P).max())
TS = lambda g: np.array([1., 8.]) / g          # plus the exact t -> infinity value, returned as 'inf'
def dec(z):
    a = 2.5 * np.tanh(z[:4]).reshape(2, 2) / np.array([[1.], [2.]]); w = 1.5 * np.tanh(z[4:6]).reshape(1, 2)
    g = np.exp(np.clip(z[6], -1.6, 1.4)); return a, w, g * 2.4 / (1 + np.exp(-z[7])), g      # f/g < 2.4
if __name__ == '__main__':
    if sys.argv[1] == 'test':
        ts = np.array([.5, 5, 50]); print('free, f=1.5 (exact 1):', ratios([], [], 1.5, 1., ts, 3, 40)[0])
        for Nx, K in ((14, 40), (20, 64)):
            r, d = ratios([(1., .4), (-1.2, .9)], [(.5, .3)], .8, .5, ts, Nx, K); print('grid', Nx, K, r, {a: round(float(b), 9) for a, b in d.items()})
        r, d = ratios([(2., 0.)], [], 1e-4, .3, np.array([60.]), 16, 60); print('weak drive vs check.py (V=2cos x, g=.3):', r, 'J/f', d['J'] / 1e-4, 'check.py D .19088, ratio 1.1012')
        sys.exit()
    rng = np.random.default_rng(int(sys.argv[1])); end = time.time() + float(sys.argv[2]); best = (9., None); ne = 0; mins = []
    def fun(z):
        global ne
        ne += 1; a, w, f, g = dec(z)
        try: r, d = ratios(a, w, f, g, TS(g))
        except Exception: return 5.
        if d['tail'] > 1e-4 or d['xt'] > 1e-4 or abs(d['heat'] / d['sig'] - 1) > 1e-3: return 5.               # unresolved: reject, never count
        return min(r.min(), d['inf'])
    while time.time() < end:
        z = rng.normal(size=8); z[7] = rng.uniform(-3, 3)
        if fun(z) > 4: continue
        o = minimize(fun, z, method='Nelder-Mead', options=dict(maxfev=150, adaptive=True), callback=lambda *_: (_ for _ in ()).throw(StopIteration) if time.time() > end else None)
        mins.append(round(float(o.fun), 4))
        if o.fun < best[0]: best = (o.fun, o.x)
    a, w, f, g = dec(best[1]); r, d = ratios(a, w, f, g, np.geomspace(.3, 60, 8) / g, 20, 60); fine = min(r.min(), d['inf'])
    print('seed', sys.argv[1], 'evals', ne, 'runs', len(mins), 'best', round(best[0], 6), 'fine grid', round(fine, 6), 'V', a.round(3).tolist(), 'w', w.round(3).tolist(), 'f %.3f g %.3f' % (f, g), 'all', sorted(mins)[:6])
