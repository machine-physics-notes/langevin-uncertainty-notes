"""Floating-point design of the bound for V = A cos x (golden check: A = 1 must reproduce ../design.py).  Everything by Gauss quadrature."""
import numpy as np, sys
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/../../low_second'); sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/../../note008')
from scipy.special import iv, ellipk, ellipe
from scipy.optimize import minimize
from red import comp, cum
from numpy.polynomial.legendre import leggauss
class Fam:
    def __init__(s,A):
        s.A=A; s.Zf=2*np.pi*iv(0,A)*np.sqrt(2*np.pi); ra=np.sqrt(A)
        s.t,s.wr=comp(0,45,60,4); s.E=A+s.t; ep=s.E/A; m=2/(ep+1)
        s.J=ra*4*np.sqrt(2*(ep+1))*ellipe(m); s.T=4/np.sqrt(2*(ep+1))*ellipk(m)/ra
        q,wq=comp(0,2*A,40,4); s.q=-q[::-1]; s.wt=wq[::-1]; e2=(s.q+A)/A; mt=(e2+1)/2
        s.Jt=ra*16*(ellipe(mt)-(1-mt)*ellipk(mt)); s.Tt=4*ellipk(mt)/ra
        s.eE=np.exp(-s.E); s.eT=np.exp(-(A+s.q)); s.F=cum(s.t,s.wr,2*np.pi/s.J)
        s.Lam=8*np.pi**2/s.Zf*(s.wr*s.eE/s.J).sum(); s.F2=2/s.Zf*(s.wr*s.F**2*s.T*s.eE).sum()
        s.M3=ra**3*64/3+3*cum(s.t,s.wr,s.J); s.v2w=(s.wt*s.Jt*s.eT).sum()/s.Zf
        s.kap2=A*A/(3+.24*A*A)
        # reduced optimum: Lam4 (scale of the problem)
        Mt=cum(s.q,s.wt,s.Tt*s.eT); M1=(s.wt*s.Tt*s.eT).sum(); ph=s.Lam*M1-cum(s.t,s.wr,4*np.pi*s.F*s.eE-2*s.Lam*s.T*s.eE); g=s.t<30
        s.wpt0=s.Lam*Mt/(s.Jt*s.eT); s.wpr0=ph/(2*s.J*s.eE)
        s.Lam4=(s.wt*s.Jt*s.wpt0**2*s.eT).sum()/s.Zf+2/s.Zf*(s.wr*s.J*s.wpr0**2*s.eE)[g].sum()-s.Lam*s.F2
    def uh2(s,gD,n=300):
        x,w=leggauss(n); x=(x+1)*np.pi/2; w=w*np.pi/2; I0,I1=iv(0,s.A),iv(1,s.A); H=np.pi*(gD*I0**2-1)
        f=gD*I0*np.exp(s.A*np.cos(x))-1-H*np.sin(x)**2*np.exp(s.A*np.cos(x))*s.A/(np.pi*I1); u=cumg(x,w,f)
        return (w*np.exp(-s.A*np.cos(x))*u*u).sum()/(np.pi*I0)
    def ints(s,p):
        c1,c2,c3,B,C,lam,s0,ak,bk,ck=p; t,q=s.t,s.q; e=C*np.exp(-lam*t); wr=s0-C+B*t+e; wpr=B-lam*e; Wr=s0-C+B*(t+1)+e/(1+lam); W1=s0-C+B+C/(1+lam)
        w=s0+c1*q+c2*q*q+c3*q**3; wp=c1+2*c2*q+3*c3*q*q; W=w+wp+2*c2+6*c3*q+6*c3+(W1-s0-c1-2*c2-6*c3)*np.exp(q); k=2/s.Zf; W_=s.wr*s.eE; V_=s.wt*s.eT/s.Zf
        b=bk*t/(t+ck)**1.5; bp=bk/(t+ck)**1.5-1.5*bk*t/(t+ck)**2.5; p0,p1,p2=s.F+b,-ak,bp-b
        return dict(wF=8*np.pi**2/s.Zf*(W_*Wr/s.J).sum(),mean=k*(W_*wr*s.T).sum()+(V_*w*s.Tt).sum(),en=k*(W_*wpr**2*s.J).sum()+(V_*wp**2*s.Jt).sum(),
          d1=np.sqrt(k*(W_*Wr**2*(s.T-4*np.pi**2/s.J)).sum()+(V_*W**2*s.Tt).sum()),
          d2=np.sqrt(k*(W_*(p0*p0*s.T+4*np.pi*p0*p1+(p1*p1+2*p0*p2)*s.J+8*np.pi*s.E*p1*p2+p2*p2*s.M3)).sum()+ak*ak*s.v2w))
    def C(s,tau):
        best=None
        for t3 in np.linspace(.1,3,146):
            for t5 in (.2,.3,.4,.5,.7,1.):
                c=max((1+t3)/2+s.kap2*(1+tau)-s.Lam/2,(1+1/t3)/3+(1+t5)/4-s.Lam/4,(1+1/t5)/5+1/3); 
                if best is None or c<best[0]: best=(c,t3,t5)
        return best
    def bound(s,p,g,eta,C,tau,U2,full=False):
        X=s.ints(p); gD=s.Lam+eta; d=X['d1']+gD*X['d2']; k=C-gD; st=min(d/k,np.sqrt(eta))
        v=2*X['wF']-X['en']-2*gD*X['mean']-gD*s.F2-2*gD*p[7]*eta-C*eta-2*d*st+k*st*st-(1+1/tau)*g*g*U2
        return (v,X,d,st,(1+1/tau)*g*g*U2) if full else v
def cumg(x,w,f):
    n=len(x); y=2*x/np.pi-1; c=np.polynomial.legendre.legfit(y,f,60); return np.polynomial.legendre.legval(y,np.polynomial.legendre.legint(c,lbnd=-1))*np.pi/2
_c={}
def gDf(A,g):
    from k4 import K4
    if (A,g) not in _c:
        M,K=(24,160) if g>=.09 else ((32,320) if g>=.045 else ((40,480) if g>=.02 else (56,800))); D,l4,bad=K4(M,K).solve([(A,0.)],g); _c[A,g]=(g*D,g**3*l4,bad)
    return _c[A,g]
P1=[.27,.09,.025,.65,.72,.5,-.09,.1125,.466,2.]
def design(A,g,eta,p0=P1,taus=(.2,.4,.7,1.2)):
    s=Fam(A); U2=max(s.uh2(s.Lam),s.uh2(s.Lam+eta)); best=None
    for tau in taus:
        c=s.C(tau); f=lambda p:-s.bound(p,g,eta,c[0],tau,U2) if p[5]>0.02 and p[9]>.02 else 1
        r=minimize(f,p0,method='Nelder-Mead',options=dict(maxiter=8000,maxfev=8000,xatol=1e-5,fatol=1e-7,adaptive=True))
        if best is None or -r.fun>best[0]: best=(-r.fun,r.x,tau,c); p0=r.x
    return s,best,U2
if __name__=='__main__':
    s=Fam(1.); print('golden A=1: Lam %.6f Lam4 %.5f F2 %.6f'%(s.Lam,s.Lam4,s.F2),s.ints(P1),'U2',s.uh2(.2214))
    for A in (.5,.6,.75,1.,1.25,1.5,1.75,2.):
        for g in (.1,.05,.025,.0125):
            gD,l4,bad=gDf(A,g); s,b,U2=design(A,g,gD-Fam(A).Lam+1e-4)
            print('A',A,'g',g,'gD %.5f g3l4 %.5f bad %.0e Lam %.5f Lam4 %.5f'%(gD,l4,bad,s.Lam,s.Lam4),'eta %.4f LB %.5f'%(gD-s.Lam,b[0]),'tau',b[2],'C %.3f'%b[3][0],np.round(b[1],3),flush=True)
