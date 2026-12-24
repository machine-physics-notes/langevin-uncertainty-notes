"""Referee's own numerics. Finite-volume Markov chain for the energy diffusion on the Reeb graph, built from
   dE = (1-<v^2>+ sF<|v|>)dtau + sqrt(2<v^2>)dW   (running, s=+-1);  same without F on trapped orbits.
Cumulants by perturbation theory of Q + k*diag(u) (no claimed formula, no use of reversibility)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
from scipy.special import erf
from scipy.optimize import brentq
Lp=2*np.pi
class Pot:
    def __init__(s,a,b):  # V=sum a_k cos kx + b_k sin kx, k=1..
        s.a=np.array(a,float); s.b=np.array(b,float); s.k=np.arange(1,len(a)+1)
        x=np.linspace(0,Lp,20001); v=s(x); i=v.argmax()
        from scipy.optimize import minimize_scalar as ms
        r=ms(lambda y:-s(np.array([y]))[0],bounds=(x[i]-1e-3,x[i]+1e-3),method='bounded',options=dict(xatol=1e-12))
        s.U=-r.fun; s.x0=r.x; i=v.argmin(); 
        r=ms(lambda y:s(np.array([y]))[0],bounds=(x[i]-1e-3,x[i]+1e-3),method='bounded',options=dict(xatol=1e-12)); s.Vm=r.fun
    def __call__(s,x):
        x=np.asarray(x); o=0*x
        for k,a,b in zip(s.k,s.a,s.b): o=o+a*np.cos(k*x)+b*np.sin(k*x)
        return o
gl_t,gl_w=np.polynomial.legendre.leggauss(400)
def comps(P,E,xg,vg):
    """components of {V<E}, starting circle at the global max x0"""
    neg=vg<E; ch=np.flatnonzero(neg[1:]!=neg[:-1])
    r=[brentq(lambda y:P(y)-E,xg[i],xg[i+1],xtol=1e-14) for i in ch]
    return [(r[2*i],r[2*i+1]) for i in range(len(r)//2)]
def Jb_Mb(P,E,ab):
    a,b=ab; th=gl_t*np.pi/2; x=(a+b)/2+(b-a)/2*np.sin(th); w=gl_w*np.pi/2*(b-a)/2*np.cos(th)
    d=np.maximum(E-P(x),0)
    return 2*np.sum(w*np.sqrt(2*d)), np.sum(w*np.exp(-P(x))*np.sqrt(2*np.pi)*erf(np.sqrt(d)))
def JT(P,E,nx=16384):
    v=P(P.x0+Lp*(np.arange(nx)+.5)/nx); J=np.empty(len(E));T=np.empty(len(E))
    for i in range(0,len(E),256):
        r=np.sqrt(2*(E[i:i+256,None]-v)); J[i:i+256]=r.mean(1)*Lp; T[i:i+256]=(1/r).mean(1)*Lp
    return J,T
class Chain:
    def __init__(s,P,nt=400,nr=1200,smax=9.):
        s.P=P; U=P.U
        xg=np.linspace(P.x0,P.x0+Lp,4001); vg=P(xg); vg[0]=vg[-1]=U+1e-9
        # trapped faces, denser at the ends
        y=(np.arange(1,nt+1)/nt); Ef=P.Vm+(U-P.Vm)*(np.sin(np.pi*y/2)); Ef[-1]=U-1e-11*(1+abs(U))
        mass=[];cen=[];child=[];faces=[]  # faces:(low cell,high cell,A=J e^-E, dE)
        prev=[];Elo=P.Vm;s.trap=[]
        for k,E in enumerate(Ef):
            cur=[]
            for ab in comps(P,E,xg,vg):
                J,M=Jb_Mb(P,E,ab); id=len(mass); kids=[c for c in prev if c[1]>=ab[0] and c[2]<=ab[1]]
                mass.append(M-sum(c[3] for c in kids)); cen.append((Elo+E)/2 if kids else (0.5*(P(np.linspace(*ab,200)).min()+E)))
                for c in kids: faces.append((c[0],id,c[4]*np.exp(-c[5]),cen[id]-cen[c[0]],0))
                cur.append((id,ab[0],ab[1],M,J,E))
            prev=cur;Elo=E
        s.Mtrap=sum(c[3] for c in prev)
        nT=len(mass)
        # running cells: E=U+s^2
        se=np.linspace(0,smax,nr+1); sc=(se[1:]+se[:-1])/2; h=se[1]
        g,w=np.polynomial.legendre.leggauss(4)
        sn=(sc[:,None]+g*h/2).ravel(); _,T=JT(P,U+sn**2); 
        m=((T*np.exp(-U-sn**2)*2*sn).reshape(nr,4)*w*h/2).sum(1)
        nx=2**17; xx=P.x0+Lp*(np.arange(nx)+.5)/nx; Vx=P(xx)
        Mof=lambda E:np.sum(np.exp(-Vx)*np.sqrt(2*np.pi)*erf(np.sqrt(np.maximum(E-Vx,0))))*Lp/nx
        m[0]=(Mof(U+se[1]**2)-Mof(U))/2
        Jf,_=JT(P,U+np.maximum(se,1e-9)**2); Ec=U+sc**2; s.sc=sc
        Ie=np.exp(-U-se**2); 
        cur_u=Lp*(Ie[:-1]-Ie[1:])/m
        mass=np.r_[mass,m,m]; u=np.r_[np.zeros(nT),cur_u,-cur_u]
        for sg,off in ((1,nT),(-1,nT+nr)):
            for i in range(1,nr): faces.append((off+i-1,off+i,Jf[i]*Ie[i],Ec[i]-Ec[i-1],sg*Lp*Ie[i]))
            for c in prev:   # junction; split if several wells touch U (weights = share of J)
                pass
        s.nT=nT;s.nr=nr
        # junction: explicit zero-mass vertex eliminated by hand: conductances in series
        # vertex h_v = sum k_i h_i / sum k_i ; trapped legs k=J_b e^-U/(U-E), running legs k=J e^-U/(E-U)
        legs=[(c[0],c[4]*np.exp(-U)/(U-cen[c[0]])) for c in prev]
        legs+=[(nT,Jf[0]*Ie[0]/(Ec[0]-U)),(nT+nr,Jf[0]*Ie[0]/(Ec[0]-U))]
        s.legs=legs;s.fc=faces;s.mass=mass;s.u=u;s.U=U;s.Ie0=Ie[0];s.n=len(mass)
        s.Z=mass.sum(); s.p=np.r_[np.zeros(nT),s._p(se,sc),-s._p(se,sc)]
        lo,hi,A,dE,dr=np.array(faces).T; s.lo=lo.astype(int);s.hi=hi.astype(int);s.K=A/dE;s.dr=dr
        s.ks=None
    def _p(s,se,sc):
        J,_=JT(s.P,s.U+sc**2); f=Lp*2*sc/J; return np.cumsum(f)*se[1]-f*se[1]/2
    def gen(s,F):
        lo,hi,K,dr=s.lo,s.hi,s.K,s.dr; R=[];C=[];Vv=[]
        def add(i,j,k): R.extend([i,i]);C.extend([j,i]);Vv.extend([k,-k])
        up=(K+F*dr/2); dn=(K-F*dr/2)     # mass-weighted rates lo->hi, hi->lo
        add(lo,hi,up);add(hi,lo,dn)
        S=sum(k for _,k in s.legs)
        # drift inside the half cell next to the vertex: F L e^-E (h_i-h_v)*sg on running cell i
        dv={s.nT:F*Lp*s.Ie0,s.nT+s.nr:-F*Lp*s.Ie0}
        for i,ki in s.legs:
            for j,kj in s.legs:
                if i!=j: add(np.array([i]),np.array([j]),np.array([(ki-dv.get(i,0))*kj/S]))
        R=np.concatenate(R);C=np.concatenate(C);Vv=np.concatenate(Vv)
        return sp.csr_matrix((Vv/s.mass[R],(R,C)),shape=(s.n,s.n))
    def cum(s,F=0.,w=None):
        """theta_1..theta_4 of largest eigenvalue of Q+k u"""
        Q=s.gen(F); n=s.n; one=np.ones(n)
        # bordered system: [Q 1; pi0^T 0]
        w0=np.exp(np.minimum(F*s.p,600)); r=s.mass*w0; r/=r.sum()   # only a bordering row (any row works)
        B=sp.bmat([[Q,sp.csr_matrix(one[:,None])],[sp.csr_matrix(r[None,:]),None]]).tocsc()
        lu=sla.splu(B); pi=lu.solve(np.r_[np.zeros(n),1.],trans='T')[:n]
        s.pi=pi; u=s.u; th=[0,pi@u]; phi=[one]
        for i in range(1,4):
            rhs=-u*phi[i-1]+sum(th[j]*phi[i-j] for j in range(1,i+1))
            f=lu.solve(np.r_[rhs,0.])[:n]; f-=pi@f; phi.append(f); th.append(pi@(u*f))
        return th[1:]
    def eig(s,k,F=0.):
        Q=s.gen(F)+sp.diags(k*s.u)
        return sla.eigs(Q.tocsc(),k=1,sigma=k*k*0.5+k*F+0.02,which='LM')[0][0].real
if __name__=="__main__":
    import time
    for nm,P in (("cos",Pot([1],[0])),("two-harm",Pot([.5,0,.5],[0,0,.2]))):
        for nt,nr in ((150,400),(300,800),(600,1600)):
            t=time.time();c=Chain(P,nt,nr);a=c.cum(0.)
            print(nm,nt,nr,"U",round(P.U,6),"Lam2 %.6f Lam4 %.6f"%(a[1],a[3]),"Mtrap/Z %.5f"%(c.Mtrap/c.Z),"t%.1f"%(time.time()-t),flush=True)
            for F in (.5,1,2.):
                a=c.cum(F); print("    F",F,"<v>/F %.6f  Q/2 %.5f"%(a[0]/F, F*a[1]/a[0]), "dev from claimed reversible weight %.1e"%np.abs(c.pi/(c.mass*np.exp(F*c.p)/np.sum(c.mass*np.exp(F*c.p)))-1)[:c.nT+300].max())
        k=.3;c=Chain(P,300,800);a=c.cum(0.)
        e1,e2=c.eig(.2),c.eig(.4); print(" eigenvalue route: Lam2",(16*e1/.04-4*e2/.16)/12, "Lam4 (2-point)",(e2/.16-e1/.04)/(.16-.04))
