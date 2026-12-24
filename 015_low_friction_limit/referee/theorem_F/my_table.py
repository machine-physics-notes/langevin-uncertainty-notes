"""Referee: numbers of the text for Theorems E and F with my own solver (my_solver.py), two grids"""
import numpy as np
from my_solver import solve, X as x
def show(lab, dV, c, g, Fs, p, grids=((14, 24), (18, 32))):
    for F in Fs:
        r = [solve(dV, c(F), g, F, K, N) for K, N in grids]
        print(f'{lab} g={g} F={F}: ' + '  '.join(f'{(q[2]-1)*F**p:+.5f}' for q in r) + '   Q/2 = ' + '  '.join(f'{q[2]:.8f}' for q in r), flush=True)
dV = -np.sin(x)
for g in (0.1, 1.0, 2.5, 4.0): show('E: V=cos x, c=1+.9cos x', dV, lambda F: 1 + 0.9*np.cos(x), g, (20, 40, 80), 2, ((12, 30), (16, 44)))
show('E: V=1.5cos x, c=1+.7 sin x', 1.5*dV, lambda F: 1 + 0.7*np.sin(x), 0.5, (20, 40, 80), 2)
for g in (0.2, 1.0, 4.0): show('const: V=cos x', dV, lambda F: np.ones_like(x), g, (40,), 4)
for g in (0.5, 1.0, 3.0): show("F: V=cos x, g-4V'/F", dV, lambda F: 1 - 4*dV/(g*F), g, (60,), 4)
show('F example: V=2cos x, c=1+.9 sin x', 2*dV, lambda F: 1 + 0.9*np.sin(x), 1.25, (4.0,), 0, ((16, 40), (22, 60)))
show('F example: V=2cos x, c=1', 2*dV, lambda F: np.ones_like(x), 1.25, (4.0,), 0, ((16, 40), (22, 60)))
show('F example: V=cos x, c=1+.9 sin x', dV, lambda F: 1 + 0.9*np.sin(x), 0.875, (4.0,), 0, ((16, 40), (22, 60)))
