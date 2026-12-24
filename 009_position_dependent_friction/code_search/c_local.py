"""how negative can equilibrium lam4 get with gam(x)? local search from the simple example: V even 3 harmonics, ln gam even 3 harmonics"""
import sys,json; sys.path.insert(0,r'.')
from solver1 import *
from scipy.optimize import minimize
xf=grid(1000); out=[]
def fn(q):
    V=lambda x:sum(q[i]*np.cos((i+1)*x) for i in range(3)); h=lambda x:sum(q[3+i]*np.cos((i+1)*x) for i in range(3)); m=np.exp(h(xf)).mean()
    return V,(lambda x:np.exp(h(x))/m)
for g in (.2,.5,1.,2.,4.):
    N=int(30+22/g**.75)
    def f(q):
        V,G=fn(q); ct=np.ptp(np.log(G(xf)))
        D,l,t=solve(V,g,61,N,G)
        return (l*g*g/D if t<1e-4 else 1.)+max(0,ct-np.log(100))**2
    r=minimize(f,[-.4,0,0,1.2,0,0],method='Nelder-Mead',options=dict(maxfev=700,xatol=1e-3,fatol=1e-6)); V,G=fn(r.x)
    c=conv(V,g,81,int(N*1.5),G,tol=1e-3); o=dict(g=g,lam4g2_over_D=c['lam4']*g*g/c['D'],contrast=float(np.ptp(np.log(G(xf)))),conv=c,x=list(map(float,r.x))); out.append(o)
    print(g,o['lam4g2_over_D'],'contrast',np.exp(o['contrast']),'ok',c['ok'],np.round(r.x,3),flush=True)
json.dump(out,open(r'c_local.json','w'),indent=1)
