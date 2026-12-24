"""Referee's own formulas by quadrature (derivation in review.md)."""
import numpy as np
from chain import Pot,JT,Jb_Mb,comps,Lp
from scipy.special import erf
class Red:
    def __init__(s,P,n=4000,smax=11.,nt=400):
        U=s.U=P.U; h=smax/n; e=h*np.arange(n+1); mid=e[:-1]+h/2
        J,T=JT(P,U+mid**2); s.J,s.T=J,T
        dp=Lp*2*mid*h/J; s.p=np.cumsum(dp)-dp/2; s.dp=dp
        s.c=Lp*np.exp(-U-mid**2); s.mdp=T*np.exp(-U-mid**2)*2*mid*h; s.rho=Lp**2/(J*T)
        # trapped: M total and I=int M_b^2 e^E/J_b dE, Gauss-Legendre in angle variable
        xg=np.linspace(P.x0,P.x0+Lp,4001); vg=P(xg); vg[0]=vg[-1]=U+1e-9
        nx=2**17; xx=P.x0+Lp*(np.arange(nx)+.5)/nx; Vx=P(xx)
        s.Mt=np.sum(np.exp(-Vx)*np.sqrt(2*np.pi)*erf(np.sqrt(np.maximum(U-Vx,0))))*Lp/nx
        t,w=np.polynomial.legendre.leggauss(nt); th=(t+1)*np.pi/4; s.I=0
        for a,b in zip(th,w*np.pi/4):
            E=P.Vm+(U-P.Vm)*np.sin(a)
            for ab in comps(P,E,xg,vg):
                Jb,M=Jb_Mb(P,E,ab); s.I+=b*(U-P.Vm)*np.cos(a)*M*M*np.exp(E)/Jb
        s.Z=s.Mt+2*s.mdp.sum()
    def lam(s):
        cdp=s.c*s.dp; L2=2*cdp.sum()/s.Z; r=cdp-L2*s.mdp
        G=np.cumsum(r[::-1])[::-1]-r/2
        t1=2/s.Z*np.sum((4*s.p*G+G*G/s.c)*s.dp); return L2,t1,L2**2/s.Z*s.I,G
    def q(s,F):
        F=float(F); sc=max(0,np.max(F*s.p-s.U-(s.J*0+np.log(1/s.c*Lp))))  # overflow guard
        ep=np.exp(F*s.p-sc); em=np.exp(-F*s.p-sc); m0=np.exp(-sc)
        Z=s.Mt*m0+np.sum(s.mdp*(ep+em)); cdp=s.c*s.dp
        A=np.sum(cdp*(ep+em))/Z
        rp=(cdp-A*s.mdp)*ep; rm=(cdp-A*s.mdp)*em
        Gp=np.cumsum(rp[::-1])[::-1]-rp/2; Gm=np.cumsum(rm[::-1])[::-1]-rm/2
        cov=(np.sum(s.p*cdp*(ep-em))/Z-A*np.sum(s.p*s.mdp*(ep-em))/Z)
        dir_=F*F/Z*(np.sum((Gp**2/ep+Gm**2/em)/s.c*s.dp)+m0*A*A*s.I)
        return A,(A+2*F*cov+dir_)/A,cov
if __name__=="__main__":
    from chain import Chain
    pots=dict(cos=([1],[0]),two=([.5,0,.5],[0,0,.2]),weak=([.1],[0]),deep=([3],[0]),twowell=([.3,1.5],[.2,0]))
    for nm,ab in pots.items():
        P=Pot(*ab); r=Red(P); r2=Red(P,8000); l,l2=r.lam(),r2.lam()
        print(nm,"Lam2 %.6f Lam4 %.6f + %.6f = %.6f"%(l2[0],l2[1],l2[2],l2[1]+l2[2]),"(half res %.6f)"%(l[1]+l[2]),"minG %.1e"%l2[3].min())
        c=Chain(P,300,900,smax=11.); a=c.cum(0.); print("   chain Lam2 %.6f Lam4 %.6f"%(a[1],a[3]))
        k6=(l2[1]+l2[2])/l2[0]
        for F in (.02,.05,.1): print("   K6 F",F,"(q-1)/F^2 %.6f  Lam4/Lam2 %.6f"%((r2.q(F)[1]-1)/F**2,k6))
        for F in (.5,1,1.5,2,2.5,3,3.5,4,5,6,8,10):
            A,q,cov=r2.q(F); s="   F %4.1f <v>/F %.6f q %.6f"%(F,A,q)
            if F<=6: a=c.cum(F); s+="   chain %.6f %.6f"%(a[0]/F,F*a[1]/a[0])
            print(s,flush=True)
    P=Pot([1],[0]);c=Chain(P,600,1600)
    for k in (.02,.04):
        e=[c.eig(j*k) for j in (1,2,3)]; A=np.array([[(j*k)**2,(j*k)**4,(j*k)**6] for j in (1,2,3)]); print("eigenvalue route k",k,np.linalg.solve(A,e))
