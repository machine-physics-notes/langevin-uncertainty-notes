# 015: first four coefficients Theta_n(F) of the reduced process, V = cos x, by quadrature on the energy graph. usage: reduced.py F [n]
import sys, numpy as np
from scipy.special import ellipk, ellipe, ellipkm1
from scipy.integrate import cumulative_simpson, simpson
F = float(sys.argv[1]); n = int(sys.argv[2]) if len(sys.argv) > 2 else 40001; L = 2 * np.pi
s = np.linspace(-34, np.log(45), n); e = np.exp(s); E = 1 + e                       # running branch, E - U = e^s
K1 = ellipkm1(e / (E + 1)); m = 2 / (E + 1)                                         # 1 - m = e/(E+1)
J = 4 * np.sqrt(2 * (E + 1)) * ellipe(m); T = 4 / np.sqrt(2 * (E + 1)) * K1
st = np.linspace(-34, np.log(2), n); et = np.exp(st); Et = 1 - et                   # trapped, U - E = e^s
q = 1 - et / 2; Kt = ellipkm1(et / 2); Tt = 4 * Kt; Jt = 16 * (ellipe(q) - et / 2 * Kt); Jt[-1] = 0
I = lambda f, x: simpson(f, x=x)
C = lambda f, x: cumulative_simpson(f, x=x, initial=0)
p = C(L / J * e, s)                                                                 # |p| from the separatrix (cut e^-34 negligible)
sg = (1, -1); w = [T * np.exp(-E + F * k * p) * e for k in sg]; wt = Tt * np.exp(-Et) * et
Z = sum(I(a, s) for a in w) + I(wt, st)
av = lambda fr, ft: (sum(I(a * f, s) for a, f in zip(w, fr)) + I(wt * ft, st)) / Z
vel = [k * L / T for k in sg]
phi = [([np.ones(n), np.ones(n)], np.ones(n))]; Th = [0.0]
for order in range(1, 5):
    prev = phi[-1]; vp = [a * b for a, b in zip(vel, prev[0])]
    Th.append(av(vp, np.zeros(n)))
    rr = [vp[i] - sum(Th[j] * phi[order - j][0][i] for j in range(1, order + 1)) for i in (0, 1)]
    rt = -sum(Th[j] * phi[order - j][1] for j in range(1, order + 1))
    fr = []
    for i, k in enumerate(sg):                                                      # J e^{-E+Fkp} phi' = int_E^inf w rho
        c = C(w[i] * rr[i], s); flux = c[-1] - c; fr.append(C(flux * np.exp(E - F * k * p) / J * e, s))
    c = C(wt * rt, st); up = c[-1] - c                                              # weight below energy Et (deeper = larger s)
    d = np.zeros(n); d[:-1] = up[:-1] / Jt[:-1] * np.exp(Et[:-1]) * et[:-1]         # phi'(E) = -(int below)/(J e^{-E}); dE = -e^s ds
    d[-1] = 2 * d[-2] - d[-3]; ft = C(d, st)
    a = av(fr, ft); phi.append(([f - a for f in fr], ft - a))
print(f'F={F} n={n}  Theta1..4 = ' + '  '.join(f'{t:.7f}' for t in Th[1:]) + f'   Q/2 = {F*Th[2]/Th[1] if F else 1:.6f}   b=(F Th2-Th1)/F^3 = {(F*Th[2]-Th[1])/F**3 if F else Th[4]:.6f}')
