"""Main-session control (2026-12-23): the violation must DISAPPEAR towards the overdamped limit, where the uncertainty relation is a theorem
(position-dependent mobility included). Uses the fresh referee's solver (code_referee/spec.py), which shares no code with the breaker's.
V = cos x, friction g (1 + b cos x), force f fixed; g increases."""
import sys, numpy as np
sys.path.insert(0, 'code_referee')
from spec import cum, cos
f = 1.6
for b in (0.9, -0.9, 0.0):
    for g in (0.4, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0):
        out = []
        for N, K in ((60, 20), (90, 30)):
            th, res, _ = cum(cos(1.0), cos(b, 1.0), g, f, N=N, K=K, c=0.5 * f / g, order=2)
            out.append(f * th[2] / th[1])
        print('b %+.1f  g %5.1f  Q/2 = %.7f  (larger basis %.7f)  <v> %.6f' % (b, g, out[0], out[1], th[1]), flush=True)
