# sharpened step 5 and final bound against the true phi1, phi2
from fd2 import *
from k4 import K4
for A,g,M,K in ((.5,.1,24,160),(1.,.1,24,160),(1.,.05,32,320),(2.,.1,28,200),(2.,.05,36,360),(2.,.025,44,620)):
    S=K4(M,K); D,l4,bad=S.solve([(A,0.)],g); lu,Om=S.lu,S.Om; gD=g*D; s=Fam(A); eta=gD-s.Lam; psi=S.vmul@S.phi-D*Om; psi-=(Om.conj()@psi)*Om; ph2=lu.solve(psi)
    f1=S.phi.reshape(K,-1)*g; f2=ph2.reshape(K,-1)*g*g; n=np.arange(K)[:,None]; nx=512; x=2*np.pi*np.arange(nx)/nx; Fm=np.exp(1j*np.outer(x,S.k)); om=(Fm@Om[:S.nk]).real
    u=((Fm@(f1[0]+np.sqrt(2)*f1[2]))/om).real; o21=((Fm@f2[1])/om).real; k=ks(A,8192); I0=iv(0,A)
    dx=2*np.pi/nx; r=(I0-np.exp(-A*np.cos(x))); Kx=np.array([0]+list(np.cumsum((r[1:]+r[:-1])/2)*dx)); pred=-g*gD*np.exp(A*np.cos(x))*Kx; print('A',A,'g',g,'flux lemma for level 1 of phi2: dev %.1e of %.1e'%(abs(o21-pred-(o21[0]*np.exp(A*np.cos(x)-A))).max(),abs(o21).max()),end=' ')
    n0=om**2*dx/(2*np.pi); n0/=n0.sum(); y=(n[::2]*abs(f1[::2])**2).sum(); cost1=2*(n0*u*o21).sum()-(n0*o21**2).sum(); z2=np.sqrt(2)*np.linalg.norm(f1[2])
    bd=2*g*gD*k['k1']*z2+g*g*gD*(2*(gD*k['Ph1']-k['Ph0'])-gD*k['KK']); print('cost1 %.3e <= %.3e (bound), u^2 would be %.3e'%(cost1,bd,(n0*u*u).sum()),end=' ')
    b=design2(A,g,eta)[1]; print('| final bound %.5f  true g3l4 %.5f'%(b[0],g**3*l4),flush=True)
