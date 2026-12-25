"""Referee 3: reduced (energy graph) quantities for a general potential, any tree of wells. Own quadrature."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import erf
L=2*np.pi
def ts(n=70,hh=0.085):                       # tanh-sinh on (0,1): returns distance to left end, distance to right end, weight
    k=np.arange(-n,n+1)*hh; s=np.pi/2*np.sinh(k); a=1/(1+np.exp(-2*s)); b=1/(1+np.exp(2*s)); return a,b,hh*np.pi*np.cosh(k)*a*b
TA,TB,TW=ts()
NT=48; tg,wg=np.polynomial.legendre.leggauss(NT); tg=(tg+1)/2; wg=wg/2
VM=np.polynomial.legendre.legvander(2*tg-1,NT-1); VI=np.linalg.inv(VM)
CI=np.array([np.polynomial.legendre.legval(2*tg-1,np.polynomial.legendre.legint(np.eye(NT)[k],lbnd=-1))/2 for k in range(NT)]).T@VI  # int_0^t
phi=lambda t:t**4*(35-84*t+70*t*t-20*t**3); dphi=lambda t:140*t**3*(1-t)**3
tt=np.linspace(0,1,4001)
class Edge: pass
class Red:
    def __init__(s,P):
        s.P=P; n=4000; x=(np.arange(n)+.2371)*L/n; d=P.d(x); cr=[]
        for i in range(n):
            a,b=x[i],x[i]+L/n
            if d[i]*P.d(b)<0: cr.append((brentq(P.d,a,b,xtol=1e-14),d[i]>0))
        s.mx=sorted(c for c,m in cr if m); s.mn=sorted(c for c,m in cr if not m)
        hs=[P.pot(c) for c in s.mx]; k=int(np.argmax(hs)); s.xs=s.mx[k]; s.U=hs[k]
        s.Z=np.exp(-P.pot(x)).mean()*L; s.J0=np.exp(P.pot(x)).mean()*L; s.Zf=s.Z*np.sqrt(2*np.pi); s.kap2=s.Z/16*(P.d(x)**2*np.exp(P.pot(x))).mean()*L
        s.inmax=sorted((((c-s.xs)%L)+s.xs,P.pot(c)) for c in s.mx if c!=s.xs); s.inmin=sorted(((c-s.xs)%L)+s.xs for c in s.mn)
        s.edges=[]; s.root=s.tree(s.xs,s.xs+L,s.U); s.running(); s.solve()
    def quad(s,l,r,lt,rt,E):                  # over (l,r); pieces split at all critical points inside; turning points at l/r flagged
        cuts=[l]+[c for c in sorted([a for a,_ in s.inmax]+s.inmin) if l<c<r]+[r]; J=T=M=0.
        for a,b in zip(cuts[:-1],cuts[1:]):
            h=b-a; X=np.where(TA<.5,a+h*TA,b-h*TB); K=E-s.P.pot(X)
            if a==l and lt: K=np.where(TA<1e-3,-s.P.d(a)*h*TA-s.dd(a)*(h*TA)**2/2,K)
            if b==r and rt: K=np.where(TB<1e-3, s.P.d(b)*h*TB-s.dd(b)*(h*TB)**2/2,K)
            K=np.maximum(K,1e-300); W=TW*h; q=np.sqrt(2*K); J+=(W*q).sum(); T+=(W/q).sum(); M+=(W*np.exp(-s.P.pot(X))*erf(np.sqrt(K))).sum()*np.sqrt(2*np.pi)
        return J,T,M
    def dd(s,x): return (s.P.d(x+1e-5)-s.P.d(x-1e-5))/2e-5
    def tree(s,l,r,top):
        im=[(h,c) for c,h in s.inmax if l<c<r]; e=Edge(); e.l,e.r,e.top=l,r,top; e.kids=[]
        if im: h,c=max(im); e.bot=h; e.kids=[s.tree(l,c,h),s.tree(c,r,h)]; m0=[x for x in s.inmin if l<x<r]
        else: m0=[x for x in s.inmin if l<x<r]; assert len(m0)==1; e.bot=s.P.pot(m0[0])
        e.m0=m0; s.edges.append(e); e.E=e.bot+(top-e.bot)*phi(tg); e.wE=(top-e.bot)*dphi(tg)*wg; e.dE=(top-e.bot)*dphi(tg)
        R=[]
        for E in e.E:
            f=lambda x:s.P.pot(x)-E
            a=brentq(f,l,m0[0],xtol=1e-15) if f(l)>0 else l; b=brentq(f,m0[-1],r,xtol=1e-15) if f(r)>0 else r
            J,T,M=s.quad(a,b,True,True,E); R.append((2*J,2*T,M))
        e.J,e.T,e.M=np.array(R).T; return e
    def running(s):
        s.run=[]
        for a,b,cl in [(s.U,s.U+1,1)]+[(s.U+1+4*i,s.U+5+4*i,0) for i in range(11)]:
            e=Edge(); e.bot,e.top=a,b; e.cl=cl; e.E=a+(b-a)*(phi(tg) if cl else tg); e.dE=(b-a)*(dphi(tg) if cl else 1+0*tg); e.wE=e.dE*wg
            e.J,e.T,_=np.array([s.quad(s.xs,s.xs+L,False,False,E) for E in e.E]).T; s.run.append(e)
    def solve(s):
        g=lambda e,f:CI@(f*e.dE); I=lambda e,f:(f*e.wE).sum()
        F0=0
        for e in s.run: e.F=F0+g(e,L/e.J); F0+=I(e,L/e.J); e.x=np.exp(-e.E)
        for e in s.edges: e.x=np.exp(-e.E)
        s.Lam=2*L*L/s.Zf*sum(I(e,e.x/e.J) for e in s.run); s.F2=2/s.Zf*sum(I(e,e.F**2*e.T*e.x) for e in s.run)
        s.Mtr=sum(I(e,e.T*e.x) for e in s.edges); Fl=s.Lam*s.Mtr; s.mass=(s.Mtr+2*sum(I(e,e.T*e.x) for e in s.run))/s.Zf
        w=0.
        f=0.
        for e in reversed(s.run): src=(2*L*e.F-2*s.Lam*e.T)*e.x; e.wp=(f+I(e,src)-g(e,src))/(2*e.J*e.x); f+=I(e,src)
        s.endflux=f-Fl
        for e in s.run: e.w=w+g(e,e.wp); w+=I(e,e.wp)
        def down(e,wt):
            e.wp=s.Lam*e.M*np.exp(e.E)/e.J; e.w=wt-(I(e,e.wp)-g(e,e.wp)); [down(k,wt-I(e,e.wp)) for k in e.kids]
        down(s.root,0.)
        al=[(e,2.) for e in s.run]+[(e,1.) for e in s.edges]
        m=sum(c*I(e,e.w*e.T*e.x) for e,c in al)/s.Zf
        for e,_ in al: e.w=e.w-m
        s.Mchk=abs(s.root.M[-1]-s.Mtr)
        tail=0.
        for e in reversed(s.run): e.G=tail+I(e,e.w*e.x)-g(e,e.w*e.x); tail+=I(e,e.w*e.x); e.W=e.G/e.x
        def dn(e,t): e.G=t+I(e,e.w*e.x)-g(e,e.w*e.x); e.W=e.G/e.x; [dn(k,t+I(e,e.w*e.x)) for k in e.kids]
        dn(s.root,tail)
        s.dir=sum(c*I(e,e.wp**2*e.J*e.x) for e,c in al)/s.Zf; s.Lam4a=s.dir-s.Lam*s.F2
        s.lin=2/s.Zf*sum(I(e,e.w*e.F*L*e.x) for e in s.run)*2          # 2<w0,|v|F>
        s.Lam4b=s.lin-s.dir-s.Lam*s.F2
        # Theorem 1 of 008, independent form: (2/Zf) int (4 p G + G^2/c) dp + trapped, dp = L dE/J, c = L e^-E (weight of the Dirichlet form on the line: J e^-E dE -> with p' = L/J), m dp = T e^-E dE
        tot=0.; GG=[]; acc=0.
        for e in reversed(s.run):
            gg=(L*L/e.J-s.Lam*e.T)*e.x; G=acc+I(e,gg)-g(e,gg); acc+=I(e,gg); c=L*e.x; tot+=I(e,(4*e.F*G+G*G/c)*L/e.J)
        s.Lam4c=2/s.Zf*tot+s.Lam**2/s.Zf*sum(I(e,e.M**2*np.exp(e.E)/e.J) for e in s.edges)
        s.dW=np.sqrt(sum(2*I(e,e.W**2*(e.T-L*L/e.J)*e.x) for e in s.run)/s.Zf+sum(I(e,e.W**2*e.T*e.x) for e in s.edges)/s.Zf)
        s.alpha=s.F2+2+2*s.kap2; s.beta=s.dW+np.sqrt(s.F2); s.Lam4=s.Lam4a
    def eta(s,g0): Q=s.Lam4-g0*g0*L*L/2; return ((np.sqrt(s.beta**2+s.alpha*Q)-s.beta)/s.alpha)**2 if Q>0 else np.nan
    def ev(s,name,x,E):                       # evaluate a graph function at position x (array), energy E (array)
        x=((x-s.xs)%L)+s.xs; out=np.zeros(np.broadcast(x,E).shape); x=np.broadcast_to(x,out.shape)
        def f(e,m):
            u=np.clip((E[m]-e.bot)/(e.top-e.bot),0,1); t=np.interp(u,phi(tt),tt) if getattr(e,'cl',1) else u
            if getattr(e,'cl',1):
                for _ in range(4): t=np.clip(t-(phi(t)-u)/np.maximum(dphi(t),1e-9),0,1)
            out[m]=np.polynomial.legendre.legval(2*t-1,VI@getattr(e,name))
        for e in s.run: f(e,(E>=e.bot)&(E<e.top))
        if name!='F':
            for e in s.edges: f(e,(x>=e.l)&(x<=e.r)&(E>=e.bot)&(E<e.top))
        return out
if __name__=='__main__':
    from sol import Pot
    for nm,ab in (('cos',[(1.,0)]),('cos.5',[(.5,0)]),('A2',[(.35,.55),(.75,-.3)]),('B2',[(.12,.2),(.3,-.1)]),('three',[(.3,.2),(-.2,.35),(.6,.1)]),('even2',[(.4,0),(.8,0)])):
        r=Red(Pot(ab)); print(nm,'U %.4f'%r.U,'edges',[(round(e.bot,3),round(e.top,3)) for e in r.edges],'mass-1 %.1e endflux %.1e Mchk %.1e'%(r.mass-1,r.endflux,r.Mchk))
        print('   Lam %.7f Lam4: Dirichlet %.8f variational %.8f Thm1-008 %.8f | F %.4f dW %.4f kap2 %.4f eta*(0) %.5f'%(r.Lam,r.Lam4a,r.Lam4b,r.Lam4c,r.F2**.5,r.dW,r.kap2,r.eta(0)))
