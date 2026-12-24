import time
import numpy as np
from scipy.special import iv
from own_solver import X, run, constants

t0 = time.time()
V = np.exp(np.sin(X)) - iv(0, 1.0)
c = np.exp(0.8 * np.sin(X + 0.6)) / iv(0, 0.8)
k = constants(V, c, 1.0)
gc = 2 * np.sqrt(k['cV'] / k['C2'])
print('extrapolation to 1/F = 0 with a polynomial of degree 5 through six forces')
FF = np.array([20., 28., 40., 56., 80., 120.])
for g in (0.5 * gc, 1.5 * gc):
    rows = []
    for F in FF:
        vm, D, D2, res, tail = run(V, c, g, F, K=11, N=34)
        rows.append([(g * F * D / vm - 1) * F * F, (vm / F - 1) * F * F, (g * D - 1) * F * F])
    a = np.linalg.solve(np.vander(1 / FF, increasing=True), np.array(rows))
    print(f'g = {g:.6f}: limit Q {a[0,0]:+.6f} (rule {g*g*k["C2"]-4*k["cV"]:+.6f})   v {a[0,1]:+.6f} (rule {k["cV"]:+.6f})   gD {a[0,2]:+.6f} (rule {g*g*k["C2"]-3*k["cV"]:+.6f});  next coefficient of <v>/F {a[1,1]:+.5f} (mine {-g*(k["VC"]+k["C2Vp"]):+.5f}), of gD {a[1,2]:+.5f}  {time.time()-t0:.0f}s', flush=True)
one = np.ones_like(X)
V2 = k['V2']
print(f'constant friction, V = exp(sin x) - I0(1), <V^2> = {V2:.6f}: 8, 7, -1 times it = {8*V2:.5f} {7*V2:.5f} {-V2:.5f}')
FF = np.array([16., 20., 26., 34., 44.])
for g in (0.7, 3.0):
    rows = []
    for F in FF:
        vm, D, D2, res, tail = run(V, one, g, F, K=11, N=30)
        rows.append([(g * F * D / vm - 1) * F ** 4, (g * D - 1) * F ** 4, (vm / F - 1) * F ** 4])
        print(f'   g = {g}  F = {F:.0f}: {rows[-1][0]:.5f} {rows[-1][1]:.5f} {rows[-1][2]:.5f}', flush=True)
    a = np.linalg.solve(np.vander(1 / FF, increasing=True), np.array(rows))
    print(f'   limit: {a[0,0]:.5f} {a[0,1]:.5f} {a[0,2]:.5f}    coefficient of the next power of 1/F: {a[1,0]:.3f} {a[1,1]:.3f} {a[1,2]:.3f}   {time.time()-t0:.0f}s', flush=True)
