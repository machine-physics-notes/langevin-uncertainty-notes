"""Low-friction reduced process, own code. Two methods.
(1) quad: closed formula with J -> J_gam. (2) chain: finite-volume discretisation on the energy graph (tree) and
direct 4th order perturbation theory; uses no formula for G. Kinetic energy general: K'(p) as function of kinetic energy e: vel(e)."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
def newt(e): return np.sqrt(2*e)
L=2*np.pi
def tree(V):
    """merge tree of wells for periodic samples V. returns list of nodes (Elo,Ehi,mask_cells,parent) ; root trap closes at max"""
    n=len(V); i0=int(np.argmax(V)); order=np.argsort(V,kind='stable')
    comp=-np.ones(n,int); nodes=[]; find={}
    def root(c):
        while nodes[c][3]>=0: c=nodes[c][3]
        return c
    for i in order:
        nb=[]
        for j in ((i-1)%n,(i+1)%n):
            if comp[j]>=0:
                r=root(comp[j])
                if r not in nb: nb.append(r)
        if not nb: nodes.append([V[i],None,[i],-1]); comp[i]=len(nodes)-1
        elif len(nb)==1: comp[i]=nb[0]; nodes[nb[0]][2].append(i)
        else:
            nodes.append([V[i],None,[i],-1]); k=len(nodes)-1; comp[i]=k
            for r in nb: nodes[r][1]=V[i]; nodes[r][3]=k
    r=root(comp[order[-1]]); nodes[r][1]=V[i0]
    def cells(k): 
        out=list(nodes[k][2])
        for q,nd in enumerate(nodes):
            if nd[3]==k: out+=cells(q)
        return out
    return [(nd[0],nd[1],np.array(cells(k)),nd[3]) for k,nd in enumerate(nodes)]
def lam_quad(V,gam,vel=newt,Zv=np.sqrt(2*np.pi),nE=1500,Emax=40.,nt=200):
    """V,gam sampled on uniform grid (values); energy grid graded at separatrix. Returns Lam2,Lam4,parts,minr' info"""
    V=V-V.min(); U=V.max(); dx=L/len(V)
    y=np.linspace(0,1,nE+1); e=Emax*y**4; em=Emax*((y[1:]+y[:-1])/2)**4; de=np.diff(e)
    s=vel(U+em[:,None]-V[None,:]); J=(gam*s).sum(1)*dx; T=(1/s).sum(1)*dx
    w=np.exp(-(U+em)); Z=Zv*np.exp(-V).sum()*dx
    # integrals over E: dp = L dE/J, c=L w, m dp = T w dE
    dp=L*de/J; p=np.cumsum(dp)-dp/2; c=L*w; mdp=T*w*de
    Lam2=2/Z*(c*dp).sum()
    I=c*dp-Lam2*mdp; G=np.cumsum(I[::-1])[::-1]-I/2
    run=2/Z*((4*p*G+G*G/c)*dp).sum()
    trap=0
    for (a,b,cl,par) in tree(V):
        if b-a<1e-12: continue
        yy=(np.arange(nt)+.5)/nt; h=(b-a)
        # grade at both ends
        E=a+h*yy*yy*(3-2*yy); dE=h*6*yy*(1-yy)/nt
        d=E[:,None]-V[cl][None,:]; ss=np.where(d>0,vel(np.maximum(d,1e-300)),0)
        Jb=2*(gam[cl]*ss).sum(1)*dx
        # M_b: weight of everything enclosed by orbit at energy E = int e^-V(x) * P(kin< E-V)
        Mb=(np.exp(-V[cl])*cdf(np.maximum(d,0),vel)).sum(1)*dx
        ok=Jb>0; trap+=(Mb[ok]**2*np.exp(E[ok])/Jb[ok]*dE[ok]).sum()
    trap*=Lam2**2/Z
    return Lam2,run+trap,run,trap,L*L/(T*J)
from scipy.special import erf
_C={}
def cdf(e,vel):
    """int over |p| with K<e of exp(-K) dp = int_0^e 2 e^-k/vel(k) dk"""
    if vel is newt: return np.sqrt(2*np.pi)*erf(np.sqrt(e))
    if vel not in _C:
        y=np.linspace(0,1,20001); k=60*y**4; km=60*((y[1:]+y[:-1])/2)**4
        _C[vel]=(k,np.concatenate([[0],np.cumsum(2*np.exp(-km)/vel(km)*np.diff(k))]))
    return np.interp(e,*_C[vel])
def lam_chain(V,gam,vel=newt,nE=3000,Emax=40.,nt=600):
    """finite-volume chain on the energy graph. each edge family = node chain; junctions glue."""
    V=V-V.min(); U=V.max(); dx=L/len(V); tr=tree(V)
    rows=[];cols=[];vals=[]; mass=[]; f=[]
    def node(m,ff): mass.append(m); f.append(ff); return len(mass)-1
    def link(i,j,k):
        rows.extend([i,j,i,j]);cols.extend([i,j,j,i]);vals.extend([k,k,-k,-k])
    # junction node for each tree node top (at energy b) and separatrix
    jun=[node(0,0) for _ in tr]
    top=[q for q,t in enumerate(tr) if t[3]<0][0]
    def Jt(E,cl):
        d=E-V[cl]; return 2*(gam[cl]*np.where(d>0,vel(np.maximum(d,1e-300)),0)).sum()*dx
    def Ms(E,cl): return (np.exp(-V[cl])*cdf(np.maximum(E-V[cl],0),vel)).sum()*dx
    for q,(a,b,cl,par) in enumerate(tr):
        ch=[k for k,t in enumerate(tr) if t[3]==q]
        if b-a<1e-12:
            for k in ch: link(jun[k],jun[q],1e12)
            continue
        yy=np.linspace(0,1,nt+1); E=a+(b-a)*yy*yy*(3-2*yy); M=np.array([Ms(e,cl) for e in E])
        ec=(E[1:]+E[:-1])/2
        prev=jun[ch[0]] if ch else None
        for k in ch[1:]: link(jun[k],prev,1e12)
        eprev=a
        for i in range(nt):
            n=node(M[i+1]-M[i],0.)
            if prev is not None:
                eh=(eprev+ec[i])/2; link(prev,n,Jt(eh,cl)*np.exp(-eh)/(ec[i]-eprev))
            prev=n; eprev=ec[i]
        eh=(eprev+b)/2; link(prev,jun[q],Jt(eh,cl)*np.exp(-eh)/(b-eprev))
    y=np.linspace(0,1,nE+1); e=U+Emax*y**4; ec=(e[1:]+e[:-1])/2
    for sg in (1,-1):
        prev=jun[top]; ep=U
        for i in range(nE):
            T=(1/vel(ec[i]-V)).sum()*dx; n=node(T*np.exp(-ec[i])*(e[i+1]-e[i]),sg*L/T)
            eh=(ep+ec[i])/2; link(prev,n,(gam*vel(eh-V)).sum()*dx*np.exp(-eh)/(ec[i]-ep)); prev=n; ep=ec[i]
    m=np.array(mass); f=np.array(f); n=len(m); Z=m.sum()
    A=coo_matrix((vals,(rows,cols)),shape=(n,n)).tocsc()   # Dirichlet form, singular (constants)
    keep=np.arange(1,n); lu=splu(A[1:,1:])                  # ground node 0
    def inv(b): 
        h=np.zeros(n); h[1:]=lu.solve(b[1:]); return h-(m@h)/Z
    p1=inv(m*f); L2=(m*f)@p1/Z
    b=m*(f*p1-L2); h=inv(b); L4=(b@h)/Z-L2*(m@(p1*p1))/Z
    return L2,L4
if __name__=='__main__':
    n=2000; x=(np.arange(n)+.5)*L/n
    for nm,V,g in [('cos',np.cos(x),1+0*x),('two',.5*np.cos(x)+.5*np.cos(3*x)+.2*np.sin(3*x),1+0*x),
                 ('cos gam=1+.9cos',np.cos(x),1+.9*np.cos(x)),('cos gam=1-.9cos',np.cos(x),1-.9*np.cos(x))]:
        r=lam_quad(V,g); print(nm,'quad',r[:4],'chain',lam_chain(V,g),flush=True)
