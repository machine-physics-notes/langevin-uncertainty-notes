"""Stickiness: A=20,w=.2,c=1,f=.716. Start at rest inside the zone's left part (trapped orbit), exact flights outside. Survival S(t) in the trap."""
import numpy as np, numba as nb, time
nb.set_num_threads(4); TP=2*np.pi
@nb.njit
def flight(A,f,w,ve,h):
    y=-w/2;v=-ve;t=0.
    if ve==0.: y-=1e-12
    while True:
        v+=.5*h*(f+A*np.sin(y));y0=y;y+=h*v;v+=.5*h*(f+A*np.sin(y));t+=h
        if y>-w/2 and v>0: return t-(y+w/2)/v if v>1e-6 else t
@nb.njit(parallel=True)
def surv(n,A,c,w,f,s0,tmax,dt,vg,tg,seed):
    out=np.zeros(n);eps_end=np.zeros(n);F0=A*np.sin(w/2)-f
    for i in nb.prange(n):
        np.random.seed(seed+i);t=0.;y=-w/2+s0;v=0.;E=0.
        while t<tmax:
            v+=.5*dt*(f+A*np.sin(y));y+=.5*dt*v
            if abs(y)<w/2:
                e=np.exp(-c/w*(1+np.cos(TP*y/w))*dt);v=e*v+np.sqrt(1-e*e)*np.random.normal()
            y+=.5*dt*v;v+=.5*dt*(f+A*np.sin(y));t+=dt
            if y>w/2: break
            if y<-w/2 and v<0:
                ve=np.sqrt(max(v*v+2*F0*(y+w/2),0.)); E=ve*ve/2      # y+w/2<0: outside, lower potential
                z=ve/vg[1];j=min(int(z),len(vg)-2);t+=tg[j]+(z-j)*(tg[j+1]-tg[j]); v=ve;y=-w/2+1e-14
        out[i]=t;eps_end[i]=E
    return out,eps_end
if __name__=='__main__':
    A,c,w,f=20.,1.,.2,.716
    # exponent of the energy diffusion B(eps)=2 int Gam v dy near the zone edge
    y=lambda s:-w/2+s
    U=lambda y:A*np.cos(y)-f*y        # V=-A cos x=+A cos y
    def B(eps):
        from scipy.optimize import brentq
        ytop=-np.arcsin(f/A); y1=brentq(lambda q:U(q)-U(-w/2)-eps,-w/2,ytop)
        th=(np.arange(4000)+.5)/4000; s=(y1+w/2)*(1-th**2); v=np.sqrt(np.maximum(2*(eps+U(-w/2)-U(s-w/2)),0))
        return 2*(c/w*(1-np.cos(TP*s/w))*v*2*th*(y1+w/2)).sum()/4000
    es=np.array([1e-5,1e-4,1e-3,1e-2]);b=np.array([B(e) for e in es]);print('trap height',U(-np.arcsin(f/A))-U(-w/2),'B exponents',np.diff(np.log(b))/np.diff(np.log(es)))
    vg=np.linspace(0,3,600);tg=np.array([flight(A,f,w,q,2e-4) for q in vg]);print('orbit time',tg[[0,10,50,200]])
    for dt,sd in ((2e-3,1),(1e-3,9*10**6)):
        t0=time.time();T,E=surv(100000,A,c,w,f,.03,3e4,dt,vg,tg,sd)
        ts=np.array([10,30,100,300,1000,3000,10000,30000-1.]);S=np.array([(T>q).mean() for q in ts])
        print('dt',dt,'S',S,'se',np.round(np.sqrt(S/1e5),6),'local exponents',np.round(np.diff(np.log(np.maximum(S,1e-9)))/np.diff(np.log(ts)),2),f'{time.time()-t0:.0f}s',flush=True)
