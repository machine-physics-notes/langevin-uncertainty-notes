"""Search for a NEGATIVE equilibrium fourth cumulant in one dimension at intermediate friction (zero-force solver k4.py).
Objective: c = lam4 g^2 / D (dimensionless; coefficient of (f/g)^2 in Q/2 - 1).  The potential's range (max - min) is a parameter kept in [0.4, 9] so the
search cannot slide to the free particle, where c = 0.  Friction in [0.15, 8]; objective c/range^2; smaller friction is covered by the low-friction theorem (THEORY.md).
usage: search.py FAMILY SEED SECONDS      FAMILY four: 4 random harmonics.  bump: two von Mises features of either sign (narrow barriers or pits).
Every evaluation counts: the running minimum is kept even if an optimiser run is cut off."""
import sys, time, numpy as np
from scipy.optimize import minimize
from k4 import K4
GRIDS = [(14, 40), (22, 90), (32, 200)]; S = {}; XS = 2 * np.pi * np.arange(2048) / 2048
def val(V, g):
    for i, (M, K) in enumerate(GRIDS):
        if g < .6 and i == 0: continue
        if g < .2 and i == 1: continue
        if (M, K) not in S: S[(M, K)] = K4(M, K)
        D, l4, bad = S[(M, K)].solve(V, g)
        if bad < 3e-6: return l4 * g * g / D, D, bad
    return None, D, bad
def shape(z, fam):
    if fam == 'four':
        A = np.asarray(z[:8]).reshape(4, 2) / np.array([[1.], [1.5], [2.5], [3.5]]); v = sum(a * np.cos(m * XS) + b * np.sin(m * XS) for m, (a, b) in enumerate(A, 1)); nh = 4
    else:
        v = np.tanh(z[0]) * np.exp(np.exp(np.clip(z[1] + 1, -1, 3.)) * (np.cos(XS) - 1)) + np.tanh(z[2]) * np.exp(np.exp(np.clip(z[3] + 1, -1, 3.)) * (np.cos(XS - z[4]) - 1)); nh = 10
    return v, nh
def dec(z, fam):
    v, nh = shape(z[:-2], fam); h = float(np.exp(np.clip(z[-2], np.log(.4), np.log(9.)))); g = float(np.exp(np.clip(z[-1], np.log(.15), np.log(8.))))
    v = v * h / max(np.ptp(v), 1e-12); c = np.fft.rfft(v) / v.size
    return [(2 * c[m].real, -2 * c[m].imag) for m in range(1, nh + 1)], g, h
if __name__ == '__main__':
    fam, seed, secs = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]); nz = dict(four=10, bump=7)[fam]
    rng = np.random.default_rng(seed); end = time.time() + secs; st = dict(ne=0, nun=0, best=9e9, z=None, runs=0)
    class Stop(Exception): pass
    def fun(z):
        if time.time() > end: raise Stop
        st['ne'] += 1; V, g, h = dec(z, fam); c, D, bad = val(V, g)
        if c is None: st['nun'] += 1; return 1e6
        c = c / h ** 2                                    # scale-free: c is of order range^2 for weak potentials
        if c < st['best']: st['best'] = c; st['z'] = np.array(z)
        return float(np.arcsinh(1e3 * c))
    try:
        while True:
            z = rng.normal(size=nz) * 1.3; st['runs'] += 1
            minimize(fun, z, method='Nelder-Mead', options=dict(maxfev=250, adaptive=True, xatol=1e-2, fatol=1e-3))
    except Stop: pass
    V, g, h = dec(st['z'], fam)
    print('family', fam, 'seed', seed, 'evaluations', st['ne'], 'unresolved', st['nun'], 'optimiser runs', st['runs'], 'smallest c/range^2 %.6g' % st['best'], 'at g %.4f range %.3f' % (g, h), 'V', np.round(V, 4).tolist(), flush=True)
