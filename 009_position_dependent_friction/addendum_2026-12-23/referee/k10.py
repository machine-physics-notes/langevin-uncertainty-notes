"""Event-driven exact-outside simulation for the thin zone: Langevin inside the zone only, conservative flights outside from a table.
First-passage times T_N to zone N; <v>=2pi/m, D=(2pi)^2 s2/(2 m^3), m,s2 = mean and variance rate per period; Q/2=pi f s2/m^2."""
import numpy as np, numba as nb, time, sys
from k8 import laws
nb.set_num_threads(4); TP=2*np.pi
def table(A,f,w,vmax):
    s,wt=np.polynomial.legendre.leggauss(600); th=(s+1)/2; z=th**3*(10-15*th+6*th*th); dz=30*th*th*(1-th)**2
    lv=np.linspace(np.log(1e-4),np.log(vmax),3000); y=w/2+(TP-w)*z
    dU=A*(np.cos(w/2)-np.cos(y))+f*(y-w/2)
    # subtract nothing: check resolution by comparing 600 and 1200 nodes in main
    v=np.sqrt(np.exp(2*lv)[:,None]+2*dU[None]); return lv,((wt/2*(TP-w)*dz)/v).sum(1)
@nb.njit
def left(A,f,w,ve,h):      # exits left with speed ve: integrate until back at the zone (+speed) or at the previous zone's right edge
    y=-w/2;v=-ve;t=0.;y-=1e-15
    while True:
        a=f+A*np.sin(y)*1.0   # force: f - A sin(x), x=pi+y -> f + A sin y
        v+=.5*h*a;y0=y;y+=h*v;v+=.5*h*(f+A*np.sin(y));t+=h
        if y>-w/2: return t,0,np.sqrt(max(ve*ve,0.))
        if y<-TP+w/2: return t,-1,np.sqrt(max(ve*ve-2*f*(TP-w),0.))
        if t>1e5: return t,2,ve
@nb.njit(parallel=True)
def sim(n,A,c,w,f,u0,nper,rec,dt,lv,tau,hout,seed):
    nr=nper//rec; TT=np.zeros((nr+1,n)); nleft=np.zeros(n); gain=2*f*(TP-w); dl=lv[1]-lv[0]
    for i in nb.prange(n):
        np.random.seed(seed+i); t=0.;k=0;kmax=0;y=-w/2;v=u0;done=False;inner=False
        while kmax<nper:
            # inside
            tz=0.
            while abs(y)<=w/2 or tz==0.:
                v+=.5*dt*(f+A*np.sin(y));y+=.5*dt*v
                if abs(y)<w/2:
                    e=np.exp(-c/w*(1+np.cos(TP*y/w))*dt);v=e*v+np.sqrt(1-e*e)*np.random.normal()
                y+=.5*dt*v;v+=.5*dt*(f+A*np.sin(y));tz+=dt
            t+=tz
            if y>0:
                t-=(y-w/2)/v if v>0 else 0.
                z=(np.log(max(v,1e-4))-lv[0])/dl;j=min(int(z),len(lv)-2);t+=tau[j]+(z-j)*(tau[j+1]-tau[j])
                v=np.sqrt(v*v+gain);y=-w/2;k+=1
                if k>kmax:
                    kmax=k
                    if k%rec==0: TT[k//rec,i]=t
            else:
                nleft[i]+=1
                tl,kk,vv=left(A,f,w,max(-v,1e-6),hout);t+=tl
                if kk==0: y=-w/2;v=vv
                elif kk==-1: y=w/2;v=-vv;k-=1
                else: TT[:,i]=np.nan;break
    return TT,nleft
def go(A,w,c,f,n,nper,nst,seed=1,tag=''):
    t0=time.time();u,vl,L,Lc=laws(A,f,c);dt=w/u/nst
    lv,tau=table(A,f,w,6*u)
    TT,nl=sim(n,A,c,w,f,u,nper,nper//10,dt,lv,tau,2e-3/np.sqrt(1+A/20),seed)
    r=nper//10
    def e(Y):
        m=(Y[10]-Y[1]).mean()/(9*r);s2=((Y[10]-Y[1]).var()-(Y[4]-Y[1]).var())/(6*r);return np.array([TP/m,np.pi*f*s2/m**2])
    F=e(TT);jk=np.array([e(np.delete(TT,b,axis=1)) for b in np.array_split(np.arange(n),50)]);se=np.sqrt(49/50*((jk-jk.mean(0))**2).sum(0))
    print(f'{tag} A={A} w={w:.5g} c={c} f={f} A_c=f/sin(w/2)={f/np.sin(w/2):.4g} u={u:.2f} zone steps={nst}: law={L:.4f} | <v>={F[0]:.4f} Q/2={F[1]:.4f}+-{se[1]:.4f} time~{TT[10].mean():.0f} left exits={nl.sum():.0f} longest period block/mean={np.nanmax(np.diff(TT,axis=0))/np.diff(TT,axis=0).mean():.1f} {time.time()-t0:.0f}s',flush=True)
if __name__=='__main__':
    f=.716
    go(5.,.2,1.,f,8000,400,200,tag='cross-check K8')
    go(40.,.2,1.,f,8000,400,200,tag='cross-check K8')
    for A in (40.,200.,1000.,10000.):
        w=.9*2*np.arcsin(f/A)
        for nst,sd in ((150,1),(300,10**6)): go(A,w,1.,f,8000,400,nst,seed=sd,tag='trap-free')
