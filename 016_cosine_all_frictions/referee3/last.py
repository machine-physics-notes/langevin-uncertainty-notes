from sol import *; from red import *; import time
ab=[(.128,-.05)]; r=Red(Pot(ab)); print('weak single harmonic: Lam %.4f Lam4 %.5f eta*(0) %.5f'%(r.Lam,r.Lam4,r.eta(0)))
for g,nx,K in ((.01,81,2000),(.03,61,900),(.06,61,500),(.06,81,800),(.2,41,200),(.4,41,120),(.7,41,120)): S=Sol(Pot(ab),g,nx,K); D,l=S.run(True); print('  g',g,nx,K,'g3l4 %.7f (phi3 %.7f) gD %.6f tail %.0e %.0e'%(g**3*l,g**3*S.l4b,g*D,*S.tail),flush=True)
rng=np.random.default_rng(5); t0=time.time(); n=0; mx=0; mr=0; mm=0
while time.time()-t0<60:
    M=rng.integers(1,6); am=rng.uniform(.2,4); ab=[tuple(am*rng.normal(size=2)/(j+1)**rng.uniform(0,1.5)) for j in range(M)]; p=Pot(ab); X=np.arange(4000)*L/4000
    if np.ptp(p.pot(X))>10: continue
    Z=np.exp(-p.pot(X)).mean()*L; k2=Z/16*(p.d(X)**2*np.exp(p.pot(X))).mean()*L
    for g in (.1,.5,2.,10.):
        S=Sol(p,g,61,int(max(40,min(160,20/g)))); w0=S.w0; Om=np.zeros((S.K,S.nx)); Om[0]=w0; p1=S.solve(S.vm(Om)); 
        if abs(p1[-3:]).max()>1e-3*abs(p1).max(): continue
        f=p1*g/w0; m=w0**2; u=f[0]+2**.5*f[2]; z2=((2*f[2]**2*m).sum()); n+=1
        mx=max(mx,(u*u*m).sum()/((1+2*k2)*z2+g*g*L*L/2)); e=f[::2]*np.sqrt(np.arange(0,S.K,2))[:,None]; y=(e**2*m).sum()
        row=sum(((e[i]/np.sqrt(2*i)+e[i+1]/np.sqrt(2*i+1))**2*m).sum() for i in range(1,len(e)-1)); mr=max(mr,row/(z2+7/6*(y-z2)))
print('E3 fuzz: rows',n,'max |u|^2/bound %.4f ; max rows>=3 / bound %.4f'%(mx,mr))
