import time
import numpy as np
from scipy.special import iv
from own_solver import X, run, constants

V = np.exp(np.sin(X)) - iv(0, 1.0)
c = np.exp(0.8 * np.sin(X + 0.6)) / iv(0, 0.8)
k = constants(V, c, 1.0)
gc = 2 * np.sqrt(k['cV'] / k['C2'])
t0 = time.time()
g = 1.5 * gc
for F in (15, 40, 80):
    for (K, N, s0) in ((8, 24, 0.0), (10, 32, 0.0), (13, 44, 0.0), (16, 36, 0.0), (13, 40, 0.5)):
        vm, D, D2, res, tail = run(V, c, g, F, K=K, N=N, s0=s0)
        q = g * F * D / vm
        print(f'   g = {g:.4f} F = {F} K={K} N={N} s0={s0}: (Q/2-1)F^2 = {(q-1)*F*F:+.7f}   (<v>/F-1)F^2 = {(vm/F-1)*F*F:+.7f}   (gD-1)F^2 = {(g*D-1)*F*F:+.7f}  D forms {abs(D-D2)/D:.0e}  tail {tail:.0e}  {time.time()-t0:.0f}s', flush=True)
