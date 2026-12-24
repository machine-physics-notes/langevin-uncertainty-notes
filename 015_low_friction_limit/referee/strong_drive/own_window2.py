import time
import numpy as np
from own_solver import X, run
t0 = time.time()
best = []
for A in (1.0, 2.0, 0.5):
    for e in (0.9,):
        V, c = A * np.cos(X), 1 + e * np.sin(X)
        for F in (4, 5, 6, 7, 8):
            row = []
            for y in (1.5, 2.5, 3.5, 4.5, 6.0):
                g = y * A / F
                vm, D, D2, res, tail = run(V, c, g, F, K=12, N=48)
                row.append(g * F * D / vm - 1)
                best.append((row[-1], A, e, F, g))
            print(f'V = {A} cos x, c = 1 + {e} sin x, F = {F}: ' + '  '.join(f'g={y*A/F:.3f}: {r:+.5f}' for y, r in zip((1.5, 2.5, 3.5, 4.5, 6.0), row)) + f'   {time.time()-t0:.0f}s', flush=True)
best.sort()
print(best[:6])
