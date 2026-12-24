import time
import numpy as np
from scipy.special import iv
from own_solver import X, run, constants

# potential and friction profile not used in the note (not trigonometric polynomials)
V = np.exp(np.sin(X)) - iv(0, 1.0)
c = np.exp(0.8 * np.sin(X + 0.6)) / iv(0, 0.8)
k = constants(V, c, 1.0)
gc = 2 * np.sqrt(k['cV'] / k['C2'])
print(f"V = exp(sin x) - I0(1), c = exp(0.8 sin(x+0.6))/I0(0.8): min c {c.min():.3f}, <c> - 1 = {c.mean()-1:.1e}, <cV> = {k['cV']:.6f}, <C^2> = {k['C2']:.6f}, g_c = {gc:.6f}, <VC> = {k['VC']:.6f}, <C^2 V'> = {k['C2Vp']:.6f}")
t0 = time.time()
for g in (0.5 * gc, 1.5 * gc):
    r1, r2, r3 = g * g * k['C2'] - 4 * k['cV'], k['cV'], g * g * k['C2'] - 3 * k['cV']
    v3 = -g * (k['VC'] + k['C2Vp'])
    print(f'g = {g:.6f}   rule: Q {r1:+.6f}   v {r2:+.6f}   gD {r3:+.6f}     my next term of <v>/F: {v3:+.6f}/F^3')
    for F in (15, 20, 30, 40, 60, 80):
        vm, D, D2, res, tail = run(V, c, g, F, K=13, N=44)
        q = g * F * D / vm
        print(f'   F = {F}: (Q/2-1)F^2 = {(q-1)*F*F:+.6f}   (<v>/F-1)F^2 = {(vm/F-1)*F*F:+.6f}   (gD-1)F^2 = {(g*D-1)*F*F:+.6f}   [v: minus rule, times F: {((vm/F-1)*F*F-r2)*F:+.5f}]   D forms agree {abs(D-D2)/D:.0e}  tail {tail:.0e}  {time.time()-t0:.0f}s', flush=True)
