from sol import *; from red import *; from chk import P; import time
from scipy.special import iv
print('E4'); 
for A,g,nx,K in ((.5,.1,61,250),(1,.1,61,250),(1,.05,81,400),(2,.05,101,400),(2,1.,81,80),(1,5.,41,40)):
    S=Sol(Pot([(A,0.)]),g,nx|1,K); D,l=S.run(); gD=g*D; f=S.p1*g/S.w0; O1=S.p2[1]*g*g/S.w0; m=S.w0**2; u=f[0]+2**.5*f[2]; z2=2**.5*f[2]
    c1=2*(u*O1*m).sum()-(O1**2*m).sum()
    n=4096; x=np.arange(n)*L/n; I0=iv(0,A); Z=L*I0; k=np.fft.fftfreq(n,1/n); V=A*np.cos(x)
    def prim(h): c=np.fft.fft(h); c[0]=0; c[1:]/=1j*k[1:]; return np.fft.ifft(c).real
    K0=prim(I0-np.exp(-V)); K0-=K0[0]; P0=prim(K0); q=lambda a:a.mean()*L; h=gD*I0*np.exp(V)-1; O=np.exp(S.U)*(-g*gD*np.interp(S.x,x,K0)); r=Red(Pot([(A,0.)])) if A<=1 else None
    best=1e9
    for c in np.linspace(-3,3,121):
        Pp=P0+c; k1=np.sqrt(q((Pp*A*np.sin(x))**2*np.exp(V))/Z); b=2*g*gD*k1*(z2**2*m).sum()**.5+g*g*gD*(2/Z*q(h*Pp)-gD/Z*q(np.exp(V)*K0**2))
        assert c1<=b+1e-12,(c,c1,b); best=min(best,b)
    j=np.linalg.lstsq(np.exp(S.U)[:,None],O1-O,rcond=None); print('A %g g %g cost1 %.7f <= min over c %.7f (all 121 c ok); O1 formula residual %.1e'%(A,g,c1,best,abs(O1-O-j[0][0]*np.exp(S.U)).max()),flush=True)
print('l4 formula without parity (A2), third-order route:'); S=Sol(Pot(P['A2']),.1,81,400); D,l=S.run(True); print(l,S.l4b,'<v phi2>',S.odd3)
print('E5 scan'); rng=np.random.default_rng(11); t0=time.time(); gs=np.geomspace(.06,6,16); nmono=0; mi=9e9; N=0; ex=[]
while time.time()-t0<80:
    M=rng.integers(1,5); am=rng.uniform(.3,3.5); ab=[tuple(am*rng.normal(size=2)/(j+1)**rng.uniform(0,1.5)) for j in range(M)]; q=[]
    if np.ptp(Pot(ab).pot(np.linspace(0,L,200)))>9: continue
    for g in gs:
        K=int(max(50,min(160,14/g))); S=Sol(Pot(ab),g,61,K); D,l=S.run(); q.append((g**3*l,g*D,max(S.tail)))
    q=np.array(q); N+=1
    if q[:,2].max()>1e-3: continue
    mi=min(mi,q[:,0].min()); assert (np.diff(q[:,1])>-1e-9).all()
    dd=np.diff(q[:,0]); 
    if dd.min()<-1e-5*q[:,0].max(): nmono+=1; ex.append((dd.min()/q[:-1,0][dd.argmin()],gs[dd.argmin()],ab,q[:,0]))
print('random V',N,'g^3 l4 not monotone in',nmono,'smallest g^3 l4',mi); ex.sort(key=lambda e:e[0])
for e in ex[:3]: print(e[0],e[1],np.round(e[2],3).tolist(),np.round(e[3],5).tolist())
