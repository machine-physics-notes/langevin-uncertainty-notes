"""Langevin: B(h/2) A(h/2) O(h) A(h/2) B(h/2); O = exact OU step at frozen x (friction g*gam(x)); noise is
additive in v at fixed x, so exact conditional law, detailed balance kept. Own per-path xoshiro via numba RNG."""
import numpy as np, numba as nb, sys, time
nb.set_num_threads(4)
@nb.njit(parallel=True,fastmath=True)
def sim(NP,V0,b,g,f,h,n0,n1,n2,seed):
    # V=V0 cos x ; returns displacement at t1, t2 after burn n0
    Y1=np.empty(NP);Y2=np.empty(NP); nc=400; m=NP//nc
    for c in nb.prange(nc):
        np.random.seed(seed+c)
        for i in range(c*m,(c+1)*m):
            x=np.random.random()*2*np.pi; v=np.random.normal()+f/g; x0=0.
            F=f+V0*np.sin(x)
            for s in range(n0+n2):
                if s==n0: x0=x
                if s==n0+n1: Y1[i]=x-x0
                v+=.5*h*F; x+=.5*h*v
                a=np.exp(-g*(1+b*np.cos(x))*h)
                v=a*v+np.sqrt(1-a*a)*np.random.normal()
                x+=.5*h*v; F=f+V0*np.sin(x); v+=.5*h*F
            Y2[i]=x-x0
    return Y1,Y2
def stats(Y1,Y2,dt,f,B=200):
    # block estimates of (k_j(t2)-k_j(t1))/dt
    def cu(y):
        y=y.reshape(B,-1); m=y.mean(1,keepdims=True); d=y-m; n=y.shape[1]; v=(d**2).mean(1); k4=(d**4).mean(1)-3*v*v*(1-2/n)
        return m[:,0],v*n/(n-1),k4
    a=cu(Y1);b=cu(Y2); vel=(b[0]-a[0])/dt; D=(b[1]-a[1])/dt/2; l4=(b[2]-a[2])/dt/24
    r={'v':vel,'D':D,'lam4':l4}
    if f: r['Q/2']=f*D/vel
    return '  '.join(f'{k}={x.mean():.5f}+-{x.std(ddof=1)/np.sqrt(B):.5f}' for k,x in r.items())
out=open('lang.txt','a')
def P(s): print(s,flush=True); out.write(s+'\n'); out.flush()
def go(tag,NP,V0,b,g,f,h,tb,t1,t2,seed):
    t=time.time(); Y=sim(NP,V0,b,g,f,h,round(tb/h),round(t1/h),round(t2/h),seed)
    P(f'{tag} NP={NP} h={h} burn={tb} t1={t1} t2={t2}: '+stats(*Y,t2-t1,f)+f'  [{time.time()-t:.0f}s]')
if __name__=='__main__':
    sim(400,1.,.9,.4,1.6,.1,2,2,4,1)
    for h,s in ((.1,10**6),(.05,2*10**6)):
        go('S1',12_000_000,-.43,.9,1.,0.,h,10,12,24,s)
        go('S2',2_000_000,1.,.9,.4,1.6,h,30,30,90,s+5000)
        go('S4',2_000_000,0.,.9,.4,1.6,h,30,30,90,s+9000)
