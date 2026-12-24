"""exact finite-time kappa4(T) from the spectral generator (moments of displacement by order-by-order propagation): what should mc4.py have measured?"""
import numpy as np, scipy.sparse as sp, json
from scipy.sparse.linalg import expm_multiply
from solver1 import dmat,grid
def k4T(U,a,g,Ts,Nx=25,N=28):
    x=grid(Nx);V=-U*np.cos(x);gam=g*(1+a*np.cos(x));s=np.exp(-V/2);A=s[:,None]*dmat(Nx)/s[None];s/=np.linalg.norm(s)
    n=np.arange(N+1.);dn=sp.diags([np.sqrt(n[1:])],[-1]);up=dn.T
    Lg=sp.kron(dn,A)-sp.kron(up,A.T)-sp.kron(sp.diags(n),sp.diags(gam)); v=sp.kron(dn+up,sp.eye(Nx))
    big=sp.kron(sp.eye(5),Lg)+sp.kron(sp.diags([np.ones(4)],[-1]),v); m=Nx*(N+1)
    y=np.zeros(5*m);y[:Nx]=s; out=[]; t0=0
    for T in Ts:
        y=expm_multiply(big.tocsr()*(T-t0),y);t0=T
        M=[s@y[j*m:j*m+Nx] for j in range(5)]          # M_j/j! moments
        out.append((T,24*M[4]-3*(2*M[2])**2,2*M[2]))
    return out
res=[]
for U,a in ((.43,.9),(.43,0.),(0.,0.)):
    r=k4T(U,a,1.,(6.,14.,30.,40.)); sl=lambda i,j:(r[j][1]-r[i][1])/(24*(r[j][0]-r[i][0]))
    res.append(dict(U=U,a=a,expected_MC_6_14=sl(0,1),slope_14_30=sl(1,2),slope_30_40=sl(2,3))); print(res[-1],flush=True)
json.dump(res,open(r'finite_time.json','w'),indent=1)
