# Step 5: reduced process with friction c(x), by explicit fluxes on the energy tree; Delta computed WITHOUT the identity, then the identity's parts
import numpy as np, sys, ref_reduced as R
L=2*np.pi; V,edges,nn,Es=R.build('lop2')
cs={'c1':lambda x:1+.5*np.cos(x)+.35*np.cos(2*x+.5),'1':lambda x:1+0*x}
cn=sys.argv[1]; c=cs[cn]
xx=np.linspace(0,L,4001)[:-1]; a=np.mean(c(xx)*V(xx))-np.mean(V(xx)); print(cn,'a = Cov_x(c,V) = %.6f'%a,'min c %.3f'%c(xx).min())
from scipy.optimize import brentq
def ints(E,iv):
    if E-Es>.5: q=np.sqrt(2*(E-V(xx))); h=L/len(xx); return h*np.sum(c(xx)*q),h*np.sum(1/q)
    S=T=0.
    for A,B in iv:
        va,vb=V(A),V(B)
        if min(va,vb)>=E: continue
        aa,bb=A,B
        if va>E: aa=brentq(lambda x:V(x)-E,A,B,xtol=1e-15,rtol=1e-15)
        if vb>E: bb=brentq(lambda x:V(x)-E,A,B,xtol=1e-15,rtol=1e-15)
        x=np.where(R.t<0,aa+(bb-aa)*R.frac,bb-(bb-aa)*R.fracr); w=R.wt*(bb-aa); q=2*(E-V(x)); ok=q>1e-13; p=np.sqrt(np.where(ok,q,1))
        S+=np.sum(np.where(ok,c(x)*p*w,0)); T+=np.sum(np.where(ok,w/p,0))
    return S,T
gx,gw=np.polynomial.legendre.leggauss(8)
def quad(e,top,nl):
    E0,E1,iv,sg,_,_=e; u=np.exp(np.linspace(np.log(1e-9),0,nl))
    if sg: m=np.unique(np.r_[E0,E0+u,E0+np.linspace(1,np.sqrt(top),2*nl)**2])
    else: l=E1-E0; m=np.unique(np.r_[E0,E0+u*l/2,E1-u*l/2,E1])
    h=np.diff(m); E=(m[:-1,None]+h[:,None]*(gx+1)/2).ravel(); w=(h[:,None]*gw/2).ravel()
    S,T=np.array([ints(x,iv) for x in E]).T
    if not sg: S,T=2*S,2*T
    return E,w,S,T
def cum(w,f): k=np.cumsum(w*f); return k-w*f/2
def tail(w,f): k=np.cumsum((w*f)[::-1])[::-1]; return k-w*f/2
for nl in (60,90):
    run=quad(edges[0],650.,nl); traps=[(e,quad(e,0,nl)) for e in edges if e[3]==0]
    E,w,J,T=run; p=cum(w,L/J); r=L*L/(T*J)
    for F in map(float,sys.argv[2].split(',')):
        lr=F*p-(E-Es); s0=lr.max(); up=np.exp(lr-s0); um=np.exp(-F*p-(E-Es)-s0); tr=np.exp(-s0)
        tw=[(e,q,np.exp(-(q[0]-Es))) for e,q in traps]; mt=sum(np.sum(q[1]*q[3]*We) for _,q,We in tw)*tr
        Z=np.sum(w*T*(up+um))+mt; av=lambda fp,fm:np.sum(w*T*(up*fp+um*fm))/Z
        rm=av(r,r); L1=F*rm; L1d=av(L/T,-L/T)
        def energy(sp,sm,st):             # sum of flux^2/weight for source s (mean zero)
            tot=0.
            fm=tail(w,T*um*sm); rest=np.sum(w*T*um*sm)+st*mt; fp=np.where(p<F-1,-(rest+cum(w,T*up*sp)),tail(w,T*up*sp))
            tot+=np.sum(w*fp**2/(J*up))+np.sum(np.where(um>0,w*fm**2/(J*np.maximum(um,1e-300)),0))
            tp=0.
            for e,q,We in tw:
                below=sum(np.sum(q2[1]*q2[3]*W2) for e2,q2,W2 in tw if e2[1]<=e[0]+1e-9 and e2[2][0][0]>=e[2][0][0]-1e-9 and e2[2][-1][1]<=e[2][-1][1]+1e-9)
                M=below+cum(q[1],q[3]*We); tp+=st**2*tr*np.sum(q[1]*M*M/(q[2]*We))
            return (tot+tp)/Z, tp/Z
        De,_=energy(L/T-L1,-L/T-L1,-L1); Eps,tp=energy(F*(r-rm),F*(r-rm),-F*rm)
        cov=av(p*r,-p*r)-av(p,-p)*rm; q=F*De/L1
        print(nl,'F %g Lam1 %.7f (direct %.7f) q %.8f identity %.8f  1-4a/F^2 %.8f  (q-1)F^2 %.5f  Cov*F^3/(-2a) %.5f  E(psi)*F^4 %.5f trapped part %.1e'%(F,L1,L1d,q,1+(2*F*cov+Eps)/rm,1-4*a/F**2,(q-1)*F*F,cov*F**3/(-2*a) if a else 0,Eps*F**4,tp),flush=True)

