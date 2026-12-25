# independent check of every step of the chain with the true phi1, phi2 (spectral, floating point)
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/../note008')
from k4 import K4
from red import *
import design; from design import pieces, terms
from uh import uh
P=[.27,.09,.025,.65,.72,.5,-.09]; ak,bk=.1123,None
nx=256
for g,M,K in ((.1,24,160),(.05,32,320),(.0125,48,640)):
    S=K4(M,K); D,l4,bad=S.solve([(1.,0.)],g); lu,Om=S.lu,S.Om; gD=g*D; eta=gD-Lam
    psi=S.vmul@S.phi-D*Om; psi-=(Om.conj()@psi)*Om; ph2=lu.solve(psi); ph2-=(Om.conj()@ph2)*Om
    n=np.arange(K)[:,None]; f1=S.phi.reshape(K,-1)*g; f2=ph2.reshape(K,-1)*g*g
    ev=n%2==0
    N=lambda f,s: (n*abs(f)**2*(ev if s else ~ev)).sum(); L2=lambda f,s:(abs(f)**2*(ev if s else ~ev)).sum()
    def vm(f): r=np.zeros_like(f); r[1:]+=np.sqrt(n[1:])*f[:-1]; r[:-1]+=np.sqrt(n[1:])*f[1:]; return r
    ve=vm(f1*ev); VE=(abs(ve[1::2])**2/n[1::2]).sum(); y=N(f1,True)
    step1=N(f2,True)-VE+gD*(L2(f1,True)-L2(f1,False))
    # physical values: f = u e^{V/2}/norm ; ground u0 = Om, value of function = (F^-1 u)/(F^-1 Om)
    x=2*np.pi*np.arange(nx)/nx; Fm=np.exp(1j*np.outer(x,S.k)); om=(Fm@Om[:S.nk]).real
    dv1=np.sqrt(n[1:])*f1[1:]       # hermite coeff of d_v phi1
    v,wv=comp(0,9,60,1.5); H=np.zeros((K,len(v))); H[0]=np.exp(-v*v/4); H[1]=v*H[0]   # scaled by e^{-v^2/4}
    for j in range(2,K): H[j]=(v*H[j-1]-np.sqrt(j-1)*H[j-2])/np.sqrt(j)
    A=(Fm@f1.T)/om[:,None]; B=(Fm@dv1.T)/om[:,None]
    evv=np.arange(K)%2==0
    o=(A[:,~evv]@H[~evv]).real; q=(B[:,evv[:K-1]]@H[:K-1][evv[:K-1]]).real; e2v=(((Fm@f2.T)/om[:,None])[:,evv]@H[evv]).real
    E=v[None,:]**2/2+np.cos(x)[:,None]; mu=2*(2*np.pi/nx)*wv[None,:]*np.exp(-np.cos(x))[:,None]/Zf*np.exp(-v*v/4)[None,:]   # times e^{-v^2/4} contained in H
    G=np.exp(-v*v/4)[None,:]
    FF=np.where(E>1,np.interp(E,Er,F),0); FFp=np.where(E>1,np.interp(E,Er,2*np.pi/J(Er)),0)
    qh=q-FFp*v[None,:]*G; rh=o-FF*G
    wt_,wpt,Wt,w_r,wpr,Wr=pieces(P); w=np.where(E>1,np.interp(E,Er,w_r),np.interp(E,Et,wt_))+P[6]
    X=terms(P); m2=mu*G
    print('g',g,'gD %.6f g3l4 %.6f bad %.0e'%(gD,g**3*l4,bad)); 
    print('  step1 (<= g3l4)',step1,' eta',eta,'<1,q>',(mu*qh).sum(),'<v,r>',(mu*v[None,:]*rh).sum(),'|q|^2+y',(mu/G*qh**2).sum()+y,'|r|^2<=|q|^2',(mu/G*rh**2).sum(),(mu/G*qh**2).sum())
    for h in (lambda E:np.exp(-(E-1)),lambda E:np.exp(-5*(E-1)),lambda E:1/(1+E)): print('  shell orth',(mu*qh*np.where(E>1,h(E),0)*v[None,:]).sum(),end='')
    lhs=2*(mu*w*v[None,:]*o).sum()-2*gD*(m2*w).sum()-X['en']; print('\n  step2: g|dv e2|^2',N(f2,True),'>=',lhs,' LB(true phi1,w)',lhs-VE+gD*(L2(f1,True)-L2(f1,False)))
    U=uh(gD)[0]; print('  e-cost: true',VE-gD*L2(f1,True),'<= 1.18 y+3.5 g2U2',1.18*y+3.5*g*g*U*U,' y',y)
    design.UH=U; print('  final LB',design.LB(P,eta,g,1.18,.4))
