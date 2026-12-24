"""numbers for the statements S1, S2, S3, S5 (own solver)"""
import numpy as np
from own_solver import X, run, constants


def table(name, V, c, gs, Fs):
    k = constants(V, c, 1.0)
    print(f"{name}: <cV> = {k['cV']:+.5f}, <C^2> = {k['C2']:.5f}")
    for g in gs:
        for F in Fs:
            vm, D, D2, res, tail = run(V, c, g, F, K=12, N=40)
            q = g * F * D / vm
            print(f"   g = {g:.4f} F = {F}: Q/2 - 1 = {q-1:+.4e}  (Q/2-1)F^2 = {(q-1)*F*F:+.5f} (rule {g*g*k['C2']-4*k['cV']:+.5f})   <v>-F = {vm-F:+.3e}  (<v>-F)F = {(vm-F)*F:+.4f}  gD-1 = {g*D-1:+.3e}")


# S1: V = cos x, c = 1 + 0.5 cos x, sign change at 2 sqrt 2 = 2.8284
table('S1 V = cos x, c = 1 + 0.5 cos x', np.cos(X), 1 + 0.5 * np.cos(X), (2.6, 2 * np.sqrt(2), 3.05), (40, 80, 160))
# S2: uncorrelated
table('S2 V = cos x, c = 1 + 0.5 sin x', np.cos(X), 1 + 0.5 * np.sin(X), (0.2, 1.0, 3.0), (20, 80, 320))
table('S2 V = cos x, c = 1 + 0.5 cos 2x', np.cos(X), 1 + 0.5 * np.cos(2 * X), (0.2, 1.0, 3.0), (20, 80, 320))
# S5: flat potential
table('S5 V = 0, c = 1 + 0.9 cos x', 0 * X, 1 + 0.9 * np.cos(X), (0.2, 1.0, 4.0), (0.5, 2, 5, 20, 80))
