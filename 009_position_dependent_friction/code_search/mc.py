"""direct Langevin simulation (BAOAB, exact OU step with local friction), forced particle; Q/2 = f D/<v>"""
import numpy as np, numba as nb, json, sys, math
@nb.njit(fastmath=True)
def sim(np_,U,g,al,f,dt,burn,T,seed):
    np.random.seed(seed); X1=np.zeros(np_);X2=np.zeros(np_); nb_=int(burn/dt); n=int(round(T/dt)); h=n//2
    for i in range(np_):
        x=2*np.pi*np.random.random(); v=np.random.normal()+f/g; x0=0.;xh=0.
        for k in range(nb_+n):
            if k==nb_: x0=x
            if k==nb_+h: xh=x
            v+=.5*dt*(U*math.sin(x)+f); x+=.5*dt*v
            c=math.exp(-g*(1+al*math.cos(x))*dt); v=c*v+math.sqrt(1-c*c)*np.random.normal()
            x+=.5*dt*v; v+=.5*dt*(U*math.sin(x)+f)
        X1[i]=xh-x0; X2[i]=x-x0
    return X1,X2
out=[]
for nm,U,al,ref in (('posdep',1.,.9,0.915785),('const',1.,0.,1.066090),('V=0 posdep',0.,.9,1.0091027),('free',0.,0.,1.)):
    for dt in (.05,.025):
        g=.4;f=1.6;n=60000;T=240.
        X1,X2=sim(n,U,g,al,f,dt,30.,T,7+int(1000*dt))
        # var growth between T/2 and T removes the boundary term
        def est(a,b): 
            J=b.mean()/T; D=(b.var()-a.var())/(T); return f*D/J, f*b.var()/(2*T)/J
        q=est(X1,X2); bs=np.array([est(X1[k::50],X2[k::50]) for k in range(50)]); se=bs.std(0,ddof=1)/50**.5
        r=dict(case=nm,dt=dt,paths=n,T=T,Qhalf_growth=float(q[0]),se_growth=float(se[0]),Qhalf_plain=float(q[1]),se_plain=float(se[1]),exact=ref); out.append(r); print(r,flush=True)
json.dump(out,open(r'mc.json','w'),indent=1)
