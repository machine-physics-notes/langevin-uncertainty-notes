"""The same two points with the author's solver (strong_drive.solve, copy in this folder) and with mine on two grids, and controls"""
import time
import numpy as np
import strong_drive as sd
from own_solver import X, run

x = np.arange(256) * 2 * np.pi / 256
t0 = time.time()
for A, e, F, g in ((1.0, 0.9, 8, 4 / 7.2), (1.0, 0.9, 4, 0.875), (2.0, 0.9, 4, 1.25)):
    print(f'V = {A} cos x, g = {g:.4f}, F = {F}')
    for name, cf in (('c = 1 + 0.9 sin x', lambda u: 1 + e * np.sin(u)), ('c = 1', lambda u: 1 + 0 * u)):
        a = [sd.solve(A * np.cos(x), -A * np.sin(x), cf(x), g, F, K, N) for K, N in ((12, 40), (16, 56))]
        b = [run(A * np.cos(X), cf(X), g, F, K=K, N=N) for K, N in ((12, 44), (16, 60))]
        print(f'   {name}: author Q/2 = {a[0][4]:.7f}, {a[1][4]:.7f};  mine {g*F*b[0][1]/b[0][0]:.7f}, {g*F*b[1][1]/b[1][0]:.7f};  <v>/F = {b[1][0]/F:.7f}, gD = {g*b[1][1]:.7f}   {time.time()-t0:.0f}s', flush=True)
