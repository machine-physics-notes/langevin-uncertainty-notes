# referee's own reduced solver: P2 finite elements on the energy tree, any V with nondegenerate or degenerate isolated critical points
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, sys
from scipy.optimize import brentq
def pots(name):
    if name=='cos': return (np.cos, lambda x:-np.sin(x))
    if name=='lop1': return (lambda x:np.cos(x)+.3*np.sin(2*x), lambda x:-np.sin(x)+.6*np.cos(2*x))
    if name=='lop2': return (lambda x:np.cos(x)+.9*np.cos(2*x+.7), lambda x:-np.sin(x)-1.8*np.sin(2*x+.7))
t=np.linspace(-3.6,3.6,361); h=t[1]-t[0]
frac=1/(1+np.exp(-np.pi*np.sinh(t)))            # distance from left end (accurate near 0)
fracr=1/(1+np.exp(np.pi*np.sinh(t)))
wt=h*np.pi*np.cosh(t)*frac*fracr
def ints(V,E,brk):
    # brk: list of intervals (a,b) monotone in V, clipped to {V<E}
    S=T=0.
    for a,b in brk:
        va,vb=V(a),V(b)
        if min(va,vb)>=E: continue
        aa,bb=a,b
        if va>E: aa=brentq(lambda x:V(x)-E,a,b,xtol=1e-15,rtol=1e-15)
        if vb>E: bb=brentq(lambda x:V(x)-E,a,b,xtol=1e-15,rtol=1e-15)
        x=np.where(t<0,aa+(bb-aa)*frac,bb-(bb-aa)*fracr); w=wt*(bb-aa)
        q=2*(E-V(x)); 
        # turning-point accuracy: use local linearisation when q is lost to rounding
        ok=q>1e-13
        p=np.sqrt(np.where(ok,q,1)); S+=np.sum(np.where(ok,p*w,0)); T+=np.sum(np.where(ok,w/p,0))
    return S,T
def build(name,ne=60,top=28.):
    V,dV=pots(name); L=2*np.pi
    xs=np.linspace(0,L,4001)+.1234; s=np.sign(dV(xs)); cr=[brentq(dV,xs[i],xs[i+1],xtol=1e-15) for i in range(4000) if s[i]*s[i+1]<0]
    cr=np.array(cr); vals=V(cr); mx=[c for c in cr if V(c+1e-3)<V(c)]
    # rotate so interval list starts at the global max
    g=max(mx,key=V); pts=[g]+sorted([(c if c>g else c+L) for c in cr if c!=g])+[g+L]
    ivs=[(pts[i],pts[i+1]) for i in range(len(pts)-1)]
    edges=[]; nodes=[0]  # edge=(E0,E1,ivs,sign,node0,node1, singular ends)
    def newn(): nodes[0]+=1; return nodes[0]-1
    top_v=newn()
    Es=V(g)
    for sg in (1,-1): edges.append((Es,Es+top,ivs,sg,top_v,newn()))
    def well(iv,Etop,ntop):
        inner=[(iv[i][1],i) for i in range(len(iv)-1) if V(iv[i][1]+1e-3)<V(iv[i][1]) ]
        if not inner:
            edges.append((min(V(iv[0][1]),V(iv[-1][0])),Etop,iv,0,newn(),ntop)); return
        m,i=max(inner,key=lambda c:V(c[0])); n=newn(); edges.append((V(m),Etop,iv,0,n,ntop))
        well(iv[:i+1],V(m),n); well(iv[i+1:],V(m),n)
    well(ivs,Es,top_v)
    return V,edges,nodes[0],Es
gx,gw=np.polynomial.legendre.leggauss(6)
def assemble(name,ne=50):
    V,edges,nn,Es=build(name); L=2*np.pi
    I=[];J=[];Kv=[];Mv=[];Dv=[];Bv=[]
    for E0,E1,iv,sg,n0,n1 in edges:
        ell=E1-E0; sv=sg if sg else 0
        q=np.linspace(0,1,ne+1); 
        lo=np.exp(np.log(1e-7)*(1-q))            # graded to a separatrix
        if sg: d=ell*np.concatenate([[0],lo*1.]) ; mesh=E0+np.unique(np.concatenate([[0],np.exp(np.linspace(np.log(1e-7),0,ne)),np.linspace(1,ell,2*ne)[1:]]))
        else:
            half=ell/2; u=half*np.concatenate([[0],lo]); mesh=np.concatenate([E0+u,(E1-u[::-1])[1:]])
        nel=len(mesh)-1; ids=np.zeros(2*nel+1,int); ids[0]=n0; ids[-1]=n1; ids[1:-1]=np.arange(nn,nn+2*nel-1); nn+=2*nel-1
        for e in range(nel):
            a,b=mesh[e],mesh[e+1]; hh=b-a
            if hh<=0: raise SystemExit('mesh')
            k=ids[2*e:2*e+3]; 
            Ke=np.zeros((3,3));Me=Ke.copy();De=Ke.copy();Be=Ke.copy()
            for g_,w_ in zip(gx,gw):
                r=(g_+1)/2; E=a+hh*r; S,T=ints(V,E,iv)
                if not sg: S*=2;T*=2
                N=np.array([(1-r)*(1-2*r),4*r*(1-r),r*(2*r-1)]); dN=np.array([4*r-3,4-8*r,4*r-1])/hh
                W=w_*hh/2*np.exp(-(E-Es))
                Ke+=W*S*np.outer(dN,dN); Me+=W*T*np.outer(N,N); De+=W*L*sv*np.outer(N,dN); Be+=W*L*sv*np.outer(N,N)
            for i in range(3):
                for j in range(3): I.append(k[i]);J.append(k[j]);Kv.append(Ke[i,j]);Mv.append(Me[i,j]);Dv.append(De[i,j]);Bv.append(Be[i,j])
    f=lambda v:sp.csc_matrix((v,(I,J)),shape=(nn,nn))
    return f(Kv),f(Mv),f(Dv),f(Bv)
def series(mats,F,nmax=5):
    K,M,D,B=mats; A=K-F*D; n=A.shape[0]; one=np.ones(n)
    m=M@one; Ab=sp.bmat([[A,m[:,None]],[m[None,:],None]],format='csc'); lu=sl.splu(Ab)
    rho=lu.solve(np.r_[np.zeros(n),1.],trans='T')[:n]; rho/=rho@m
    fs=[one]; Th=[0]
    for k in range(1,nmax+1):
        th=rho@(B@fs[-1]); Th.append(th)
        rhs=B@fs[k-1]-sum(Th[j]*(M@fs[k-j]) for j in range(1,k+1))
        u=lu.solve(np.r_[rhs,0.])[:n]; u-=(rho@(M@u))*one; fs.append(u)
    return Th[1:]
def principal(mats,F,kap):
    K,M,D,B=mats; A=(-(K-F*D)+kap*B)
    w=sl.eigs(A,k=3,M=M,sigma=kap*(kap+F)+3.0,which='LM',return_eigenvectors=False); return max(w.real)
if __name__=='__main__':
    name=sys.argv[1]
    for ne in (25,50):
        m=assemble(name,ne)
        for F in (0.,.1,.5,1.,-1.): print(name,ne,'F',F,*['%.7f'%x for x in series(m,F)],flush=True)
        for F,k in ((1.,.4),(.5,1.)): print(' sym',F,k,principal(m,F,k),principal(m,F,-k-F))

