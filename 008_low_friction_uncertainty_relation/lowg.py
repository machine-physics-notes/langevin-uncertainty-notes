"""Full solver at small friction against the low-friction formula.  usage: lowg.py g  a1 b1 [a2 b2 ...]"""
import sys, time, numpy as np
from k4 import K4
g = float(sys.argv[1]); z = [float(a) for a in sys.argv[2:]]; V = list(zip(z[::2], z[1::2]))
for M, K in ((16, 80), (24, 160), (32, 320), (48, 640), (64, 1000), (96, 1600), (128, 2600)):
    t = time.time(); D, l4, bad = K4(M, K).solve(V, g)
    print('g', g, 'V', V, 'grid', M, K, 'g*D %.7f g^3*lam4 %.7f lam4/D*g^2 %.6f unresolved %.1e  %.0fs' % (g * D, g ** 3 * l4, l4 / D * g * g, bad, time.time() - t), flush=True)
    if bad < 1e-9: break
