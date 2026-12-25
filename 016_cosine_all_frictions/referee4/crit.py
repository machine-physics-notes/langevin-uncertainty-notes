"""README Theorem 3: size of g0 at A = 0.5 and 1: g D(g) from own solver, Lam = lim g D from the energy integral, eta* values of THEOREM_G.md (g0^2 term neglected, so g0 is slightly overestimated)"""
import numpy as np
from solver import solve
from ownF import setup
from scipy.special import iv, ellipe
for A,eta in ((.5,.0251),(1.,.0082)):
    s,ws,x,wx=setup(); J=4*np.sqrt(2*(s*s+2*A))*ellipe(2*A/(s*s+2*A)); Zf=(2*np.pi)**1.5*iv(0,A); Lam=2*(2*np.pi)**2/Zf*(ws*2*s*np.exp(-A-s*s)/J).sum()
    print('A',A,'Lam %.6f'%Lam)
    for g in (.02,.01,.005,.0025):
        r=solve(A,g,int(14+1.2/g**.5),int(35/g)); print('   g %.4f gD-Lam %.5f  eta* %.4f'%(g,r[0]-Lam,eta),'g3l4 %.5f'%r[1],flush=True)
