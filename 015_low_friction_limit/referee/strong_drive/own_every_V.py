"""Claim to test: for every nonconstant V and every g the friction c = 1 - (4/(g F)) V'(x)  (mean 1, <cV> = 0, close to constant)
gives Q/2 - 1 = -8 <V^2>/F^4 + O(F^-5) at strong drive.   Sum of orders with C = -(a/F) V: (g^2 a^2 - 8 g a + 8) <V^2>/F^4, minimum at g a = 4."""
import time
import numpy as np
from scipy.special import iv
import strong_drive as sd
from own_solver import X, run, deriv

x = np.arange(256) * 2 * np.pi / 256
t0 = time.time()
pots = {'cos x': lambda u: np.cos(u), 'cos x + 0.4 sin 2x': lambda u: np.cos(u) + 0.4 * np.sin(2 * u), 'exp(sin x) - I0(1)': lambda u: np.exp(np.sin(u)) - iv(0, 1.0)}
for name, f in pots.items():
    V = f(X)
    dV = deriv(V)
    V2 = (V * V).mean() - V.mean() ** 2
    for g in (0.5, 1.0, 3.0):
        row = []
        for F in (20, 30, 40, 60):
            c = 1 - 4 / (g * F) * dV
            vm, D, D2, res, tail = run(V, c, g, F, K=12, N=34)
            row.append((g * F * D / vm - 1) * F ** 4 / V2)
        c0 = 1 - 4 / (g * 30) * dV[::2]
        au = sd.solve(V[::2], dV[::2], c0, g, 30, 12, 24)[4]
        print(f'V = {name}, g = {g}: (Q/2-1) F^4/<V^2> = ' + ' '.join(f'{r:+.4f}' for r in row) + f'  at F = 20, 30, 40, 60 (expected -8); author\'s solver at F = 30: {(au-1)*30**4/V2:+.4f}; min c at F = 20: {(1-4/(g*20)*dV).min():.3f}; <cV> {(c*(V-V.mean())).mean():.0e}  {time.time()-t0:.0f}s', flush=True)
