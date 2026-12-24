"""Full DRIVEN solver of the earlier note (second_order.Ring.half_q; shares no code with lowfric_driven.py) at small friction, force f = g F.
usage: lowg_driven.py F g a1 b1 [a2 b2 ...]"""
import sys, time, numpy as np
from second_order import Ring
F = float(sys.argv[1]); g = float(sys.argv[2]); z = [float(a) for a in sys.argv[3:]]; V = list(zip(z[::2], z[1::2]))
for Nx, K in ((24, 160), (32, 320), (48, 640), (64, 1000), (96, 1600)):
    t = time.time(); hq, bad, Jv = Ring(Nx, K).half_q(V, [], g * F, g)
    print('F', F, 'g', g, 'V', V, 'grid', Nx, K, '<v>/F %.7f Q/2 %.6f unresolved %.1e %.0fs' % (Jv / F, hq, bad, time.time() - t), flush=True)
    if bad < 1e-8: break
