import numpy as np, time
from k9 import surv, flight
A,c,w,f=20.,1.,.2,.716
vg=np.linspace(0,3,3000);vg[0]=0;tg=np.array([flight(A,f,w,q,4e-4) for q in np.r_[1e-4,vg[1:]]])
F0=A*np.sin(w/2)-f
print('F0',F0,'predicted local exponents: fixed start -5/3, equilibrium start (uniform in energy) -2/3')
ts=np.array([30,100,300,1000,3000,10000,30000,100000-1.])
for s0,n in ((.01,400000),(.004,300000)):
  for dt,sd in ((2e-3,1),(1e-3,9*10**6)):
    t0=time.time();T,E=surv(n,A,c,w,f,s0,1e5,dt,vg,tg,sd);S=np.array([(T>q).mean() for q in ts])
    print('s0',s0,'dt',dt,'S',np.array2string(S,precision=3),'counts',(S*n).round().astype(int),'local exponents',np.round(np.diff(np.log(np.maximum(S,1e-9)))/np.diff(np.log(ts)),2),f'mean T={T.mean():.1f} {time.time()-t0:.0f}s',flush=True)
