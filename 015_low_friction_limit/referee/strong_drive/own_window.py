"""Uncorrelated friction with V = cos x: is Q/2 < 1 possible?   c = 1 + e sin x, <cV> = 0 exactly.
Sum of the three terms with y = g F:  (Q/2 - 1) F^4 ~ e^2 y^2/2 - 4 e y + 4   (minimum -4 at e y = 4).
"""
import io, contextlib, time
from fractions import Fraction as Q
import numpy as np
from own_solver import X, run
from own_exact import real, add, one, test

# exact order F^-4 coefficient as g -> 0
for g in (Q(1, 10), Q(1, 100), Q(1, 1000)):
    with contextlib.redirect_stdout(io.StringIO()):
        v, gd, q = test(real({1: (1, 0)}), add(one, real({1: (0, Q(9, 10))})), g, 4, '')
    print(f'exact, V = cos x, c = 1 + 0.9 sin x, g = {float(g)}: F^-2: {float(q[2]):+.6g} (g^2 e^2/2 = {float(g*g*Q(81,200)):+.6g}), F^-3: {float(q[3]):+.6g} (-4 g e = {float(-4*g*Q(9,10)):+.6g}), F^-4: {float(q[4]):+.6f} (g -> 0: 4)')

t0 = time.time()
e = 0.9
V, c = np.cos(X), 1 + e * np.sin(X)
print('full dynamics, V = cos x, c = 1 + 0.9 sin x (<cV> = 0), g = 4/(0.9 F):')
for F in (40, 20, 14, 10, 8):
    g = 4 / (e * F)
    out = []
    for K, N in ((12, 44), (16, 64)):
        vm, D, D2, res, tail = run(V, c, g, F, K=K, N=N)
        out.append(g * F * D / vm - 1)
    three = (e * e * g * g * F * F / 2 - 4 * e * g * F + 4) / F ** 4
    print(f'   F = {F:3d}, g = {g:.4f}: Q/2 - 1 = {out[0]:+.6e}, finer grid {out[1]:+.6e}   times F^4 {out[1]*F**4:+.4f}   three terms {three:+.3e}   constant friction would give about {4/F**4:+.1e}   {time.time()-t0:.0f}s', flush=True)
