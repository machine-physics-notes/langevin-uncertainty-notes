"""Weak-noise, low-friction prediction for the running state against the full solver.
Prediction (main session, derived by averaging the energy over one period; assumes the running state dominates,
friction g -> 0 at fixed F = f/g, and energy spread << kinetic energy):
   Q/2 -> ( dlnT/dlnJ )^2 at E*,   T(E) = int dx/p,  J(E) = int gam p dx,  p = sqrt(2(E - V)),  J(E*) = 2 pi F.
"""
import sys, numpy as np
from scipy.special import ive
from scipy.optimize import brentq
import inf1
x = np.linspace(0, 2*np.pi, 4001)[:-1]; dx = x[1]-x[0]
def wn(A, kap, F, x0=0.0):
    V = A*np.cos(x); gam = np.exp(kap*(np.cos(x-x0)-1))/ive(0, kap)
    J = lambda E: np.sum(gam*np.sqrt(2*(E-V)))*dx
    E = brentq(lambda E: J(E)-2*np.pi*F, A+1e-9, A+F*F*4+10)
    p = np.sqrt(2*(E-V)); T = np.sum(1/p)*dx; Tp = -np.sum(p**-3)*dx; Jp = np.sum(gam/p)*dx
    return (J(E)*Tp/(T*Jp))**2, p.min(), p.max()
for (A, kap, F) in ((1,1,6),(3,3,8),(3,3,6),(5,4,8),(5,4,10),(8,5,10)):
    q, p0, P = wn(A, kap, F)
    row = [A, kap, F, round(q,4), round(p0,2), round(P,2)]
    for g in (0.2, 0.1, 0.05):
        r = inf1.resolved(A, 0, kap, 0, g, g*F)
        row.append(None if r is None else round(float(r[0]),4))
    print(row, flush=True)
