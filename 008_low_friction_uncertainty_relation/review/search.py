"""random search for counterexamples to K1,K4,K5,K7"""
import numpy as np
from chain import Pot,JT,Lp
from formulas import Red
rng=np.random.default_rng(8); mono=0; w=dict(jt=9,djt=-9,l4=9,q=9,k6=0);nonmono=0;worst=None
Fs=[.3,1,2,3,5,8]
for i in range(150):
    K=rng.integers(1,6); amp=10**rng.uniform(-1.7,.7); a=rng.normal(size=K);b=rng.normal(size=K); n=np.hypot(a,b).sum()
    P=Pot(a*amp/n,b*amp/n)
    E=P.U+np.geomspace(1e-5,60,300)*(1 if amp>.2 else amp*5); J,T=JT(P,E,8192); jt=J*T/Lp**2
    w['jt']=min(w['jt'],(jt-1).min()); w['djt']=max(w['djt'],np.max(np.diff(jt)/jt[1:]))
    r=Red(P,1500,11.,60); l=r.lam(); L4=l[1]+l[2]; qs=[r.q(F)[1] for F in Fs]
    if L4<w['l4']: w['l4']=L4; worst=(amp,K)
    w['q']=min(w['q'],min(qs)); 
    if np.any(np.diff(qs)<0): nonmono+=1
    if i%15==0: print(i,"amp %.3f K %d Lam2 %.4f Lam4 %.3e q"%(amp,K,l[0],L4),np.round(qs,4),flush=True)
print("min(JT/L^2-1) %.2e, max relative increase of JT %.2e, min Lam4 %.3e at"%(w['jt'],w['djt'],w['l4']),worst,", min q",w['q'],", non-monotone q in",nonmono,"of 150")
