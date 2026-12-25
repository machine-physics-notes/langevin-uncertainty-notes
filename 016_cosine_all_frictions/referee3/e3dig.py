from sol import *; from red import L; import time
def ratio(ab,g,nx,K):
    p=Pot(ab); X=np.arange(8000)*L/8000; Z=np.exp(-p.pot(X)).mean()*L; k2=Z/16*(p.d(X)**2*np.exp(p.pot(X))).mean()*L
    S=Sol(p,g,nx,K); w0=S.w0; Om=np.zeros((S.K,S.nx)); Om[0]=w0; vO=S.vm(Om); p1=S.solve(vO); gD=g*(vO*p1).sum()
    f=p1*g/w0; m=w0**2; u=f[0]+2**.5*f[2]; z2=((2*f[2]**2*m).sum()); u2=(u*u*m).sum()
    # flux of level 1 and derivative identity u' = g h + V' z_2 (spectral derivative)
    k=np.fft.fftfreq(nx,1/nx); du=np.fft.ifft(1j*k*np.fft.fft(u)).real; h=gD*Z*np.exp(S.U)/L-1; r1=abs(du-g*h-p.d(S.x)*2**.5*f[2]).max()/max(abs(du).max(),1e-30)
    fu=abs(np.fft.fft(u)); return u2/((1+2*k2)*z2+g*g*L*L/2),k2,z2,u2,r1,abs(f[1]-1-h).max()/abs(f[1]).max(),fu[nx//2-2:nx//2+3].max()/fu.max(),abs(p1[-3:]).max()/abs(p1).max(),gD-L*L/(Z*np.exp(p.pot(X)).mean()*L)
if __name__=='__main__':
    rng=np.random.default_rng(5); t0=time.time(); R=[]
    while time.time()-t0<50:
        M=rng.integers(1,6); am=rng.uniform(.2,4); ab=[tuple(am*rng.normal(size=2)/(j+1)**rng.uniform(0,1.5)) for j in range(M)]; p=Pot(ab); X=np.arange(4000)*L/4000
        if np.ptp(p.pot(X))>10: continue
        for g in (.1,.5,2.,10.): R.append((ratio(ab,g,61,int(max(40,min(160,20/g)))),g,ab))
    R.sort(key=lambda e:-e[0][0]); print('cases',len(R)); print('ratio kap2 |z2|^2 |u|^2 ode-residual flux-residual x-tail tail gD-bound')
    for q,g,ab in R[:6]:
        print('g',g,np.round(ab,4).tolist()); print('   nx 61 ',' '.join('%.3g'%a for a in q))
        for nx,K in ((101,int(max(60,20/g))),(181,int(max(80,30/g)))): print('   nx',nx,' '.join('%.3g'%a for a in ratio(ab,g,nx,K)),flush=True)
