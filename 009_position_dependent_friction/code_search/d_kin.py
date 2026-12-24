"""Task D: general kinetic energy K(p), reduced process. vel(e)=K'(p) as function of kinetic energy e.
vel = c1*tanh(sqrt(2 e/m0)/c1) + (c2)*sigmoid((e-e1)/w)-offset ; 1/K' concave near the step."""
import sys,json; sys.path.insert(0,r'.')
from reduced import *
import reduced
from scipy.optimize import differential_evolution
n=200; x=(np.arange(n)+.5)*L/n
def mk(q):
    c1,c2,e1,w,U,kap,h2,c0,k2=[*q]
    c1,c2,w,U,kap,k2=map(np.exp,(c1,c2,w,U,kap,k2)); s0=1/(1+np.exp(e1/w))
    def vel(e): return c1*np.tanh(np.sqrt(2*e)/c1)+c2*(1/(1+np.exp(np.clip(-(e-e1)/w,-700,700)))-s0)
    V=np.exp(kap*(np.cos(x)-1))+h2*np.exp(k2*(np.cos(x-c0)-1)); V=V-V.min(); V=V/V.max()*U
    return V,vel
def total(vel):
    y=np.linspace(0,1,4001);k=60*y**4;km=60*((y[1:]+y[:-1])/2)**4;return (2*np.exp(-km)/vel(km)*np.diff(k)).sum()
def pvar(vel):
    y=np.linspace(0,1,4001);k=60*y**4;km=60*((y[1:]+y[:-1])/2)**4;d=np.diff(k)/vel(km);p=np.cumsum(d)-d/2;return (p*p*np.exp(-km)*d).sum()/(np.exp(-km)*d).sum()
bd=[(np.log(.1),np.log(3)),(np.log(.05),np.log(30)),(0,5),(np.log(.05),np.log(1)),(np.log(.02),np.log(5)),(np.log(.3),np.log(60)),(-1,1),(0,6.28),(np.log(.3),np.log(60))]
def f(q,nE=300):
    V,vel=mk(q); reduced._C.clear(); a=lam_quad(V,1+0*x,vel=vel,Zv=total(vel),nE=nE,nt=40); return a[1]/a[0]**2/pvar(vel)
if __name__=='__main__':
    out={}
    V,vel=mk([0,-20,1,0,0,0,0,0,0]); reduced._C.clear(); a=lam_quad(V,1+0*x,vel=vel,Zv=total(vel)); print('check quad/chain',a[:2],lam_chain(V,1+0*x,vel=vel))
    for sd in (1,2):
        r=differential_evolution(f,bd,maxiter=60,popsize=8,seed=sd,polish=False,tol=1e-9)
        V,vel=mk(r.x); reduced._C.clear(); a=lam_quad(V,1+0*x,vel=vel,Zv=total(vel),nE=4000,nt=300); ch=lam_chain(V,1+0*x,vel=vel,nE=5000)
        out['seed%d'%sd]=dict(evals=int(r.nfev),best=float(r.fun),quad=[float(z) for z in a[:4]],chain=[float(z) for z in ch],pvar=float(pvar(vel)),x=list(map(float,r.x))); print(out['seed%d'%sd],flush=True)
    json.dump(out,open(r'd_kin.json','w'),indent=1)
