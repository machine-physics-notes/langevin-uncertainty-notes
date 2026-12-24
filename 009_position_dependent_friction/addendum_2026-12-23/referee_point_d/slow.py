from fp import *
import json
o=FP(P,60,240,4,1.5); v,D=o.run(); c=o.c
r=o.vmul(c)-v*c; lam=-0.0562; R=0.03; A=0; m=8; pr=0
for j in range(m):
    z=lam+R*np.exp(2j*np.pi*(j+.5)/m); s=FP(P,60,240,4,1.5,shift=z)
    x=-s.solve(r)                       # (z-L)^-1 r
    A+=s.vm(x)*R*np.exp(2j*np.pi*(j+.5)/m)/m
print("C_vv slow-mode amplitude",A,"contribution to D =A/|lam|",A/0.0562,"of",D)
# population statistics of steady state: x density at locked well and v near 0
k=o.k; x=np.linspace(0,2*np.pi,9)[:-1]
from numpy.polynomial.hermite_e import hermeval
from math import lgamma
vg=np.linspace(-8,20,561); w=(vg-4)/1.5; H=[np.ones_like(w),w]
for n in range(1,o.N-1): H.append((w*H[n]-np.sqrt(n)*H[n-1])/np.sqrt(n+1))
H=np.array(H)*np.exp(-w*w/2)/np.sqrt(2*np.pi)/1.5
xg=np.linspace(0,2*np.pi,257)[:-1]; E=np.exp(1j*np.outer(xg,k))
p=np.einsum('xk,nk,nv->xv',E,c,H,optimize=True).real; dx=xg[1]; dv=vg[1]-vg[0]
print("norm",p.sum()*dx*dv/2/np.pi,"min p",p.min(),"max",p.max())
print("P(|v|<1.5,|x-5.938|<.6)",p[np.abs(xg-5.938)<.6][:,np.abs(vg)<1.5].sum()*dx*dv/2/np.pi)
