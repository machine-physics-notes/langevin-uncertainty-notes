"""python search.py MODE g OBJ seconds seed. MODE B: constant friction; C: position dependent (mean gam =1).
Shapes: 4 (B) or 2+3 (C) periodic von Mises bumps/pits of any sign, width 0.08..1.5, plus sawtooth term. DE with family-seeded initial population."""
import sys,json,time; sys.path.insert(0,r'.')
from solver1 import *
from scipy.optimize import differential_evolution
XF=grid(1024)
def bump(x,h,c,lk): return h*np.exp(np.exp(lk)*(np.cos(x-c)-1))
LK=(np.log(.4),np.log(150.))
def saw(x,h,e):
    e=e+.25
    return h*np.arctan2(np.sin(x),np.exp(e)+np.cos(x)) if e>0 else h*np.sin(x)
def make(q,mode):
    nb=4 if mode=='B' else 2
    def raw(x):
        r=0*x
        for i in range(nb): r=r+bump(x,*q[3*i:3*i+3])
        return r+saw(x,q[3*nb],q[3*nb+1])
    v=raw(XF); lo,rg=v.min(),max(np.ptp(v),1e-6); R=np.exp(q[3*nb+2])
    V=lambda x:(raw(x)-lo)/rg*R
    if mode=='B': return V,None
    k=3*nb+3
    def rg_(x): return sum(bump(x,*q[k+3*i:k+3*i+3]) for i in range(3))
    w=rg_(XF); a,b=w.min(),max(np.ptp(w),1e-6); C=q[k+9]
    if q[k+10]>0: G=lambda x:np.exp(C*(rg_(x)-a)/b)
    else: G=lambda x:1+(np.exp(C)-1)*(rg_(x)-a)/b
    mean=G(XF).mean(); return V,(lambda x:G(x)/mean)
FIX=[None]
def bounds(mode):
    b1=[(-1,1),(0,2*np.pi),LK]; b=b1*(4 if mode=='B' else 2)+[(-.5,.5),(-.5,1.5),(np.log(.2 if mode=='B' else .02),np.log(6.))]
    if FIX[0]: b[-1]=(np.log(FIX[0])-1e-6,np.log(FIX[0])+1e-6)
    if mode=='C': b+=b1*3+[(0,np.log(300.)),(-1,1)]
    return b
def base(g): return (101,int(np.clip(16+16/g**.75,16,420)))
def ev(q,mode,g):
    V,G=make(q,mode); Nx,N=base(g)
    kap=np.exp(max(q[2:12 if mode=='B' else 6:3])); Nx=int(np.clip(45+5.5*kap**.5+4*np.exp(q[14 if mode=='B' else 8])**.5,51,141))//2*2+1
    for it in range(4):
        D,l,tv,tx=solve(V,g,Nx,N,G,full='tails'); t=max(tv,tx)
        if t<3e-6 or (Nx>=171 and tv<1e-6) or (N>=600 and tx<1e-6): break
        if tx>1e-6: Nx=min(171,int(Nx*1.35)//2*2+1)
        if tv>1e-6: N=min(600,int(N*1.5))
    v=V(XF); dv=np.gradient(v,XF); gs=0. if G is None else np.std(G(XF))
    return D,l,t,np.ptp(v),(dv**2).mean(),gs
def seeds(mode,rng,n):
    b=np.array(bounds(mode)); P=b[:,0]+(b[:,1]-b[:,0])*rng.random((n,len(b)))
    lk=np.log
    fam=[ # billiard; barrier-well-barrier; pit; two pits; two scales; sawtooth
      [1,3,lk(120),0,1,0,0,1,0,0,1,0,0,0],[1,2.8,lk(100),1,3.5,lk(100),-1,3.15,lk(100),0,1,0,0,0],[-1,3,lk(100),0,1,0,0,1,0,0,1,0,0,0],
      [-1,2,lk(60),-1,4,lk(60),0,1,0,0,1,0,0,0],[1,3,lk(1),.4,3,lk(120),.4,1,lk(120),.4,5,lk(120),0,0],[0,1,0,0,1,0,0,1,0,0,1,0,.5,.05],[.1,1,lk(100),0,1,0,0,1,0,0,1,0,-.5,.3]]
    if mode=='B':
        for i in range(min(n,21)): P[i,:14]=np.array(fam[i%7]); P[i,14]=np.log([.3,1.5,5][i//7])
        P=np.clip(P,b[:,0],b[:,1])
    else:
        for i in range(n//3): P[i,9+0:18]=np.concatenate([P[i,:6]*1.,P[i,9+6:18]])   # friction on the potential features
    return P
def tol(t): return t<1e-4
if __name__=='__main__':
    mode,g,obj,T,seed=sys.argv[1],float(sys.argv[2]),sys.argv[3],float(sys.argv[4]),int(sys.argv[5])
    if obj[0]=='R': FIX[0]=float(obj[1:])
    t0=time.time(); rec=[]; rej=[0]
    def val(r):
        D,l,t,R,F2,gs=r
        if obj=='range' or obj[0]=='R': return l*g*g/D/(R*R+gs*gs)
        if obj=='slope': return l/(D*F2)
        if obj=='plain': return l*g*g/D
    def f(q):
        if time.time()-t0>T: return 1e6
        r=ev(q,mode,g)
        if not tol(r[2]) or not np.isfinite(r[1]): rej[0]+=1; return 1e3
        rec.append([val(r)]+[float(z) for z in r]+list(map(float,q))); return rec[-1][0]
    rng=np.random.default_rng(seed); n=60 if g>=.1 else 40
    differential_evolution(f,bounds(mode),init=seeds(mode,rng,n),maxiter=100000,tol=0,atol=0,polish=False,seed=seed,mutation=(.4,.9),recombination=.8,callback=lambda x,convergence:time.time()-t0>T)
    A=np.array(rec); i=A[:,0].argmin(); q=A[i,7:]; V,G=make(q,mode)
    c=conv(V,g,max(131,base(g)[0]),max(40,int(base(g)[1]*1.3)),G,tol=1e-3,maxit=3,cap=(301,900))
    # brief's literal normalisation lam4*<V'^2>/D ; most negative lam4 seen
    o=dict(mode=mode,g=g,obj=obj,seed=seed,evaluations=len(rec)+rej[0],rejected=rej[0],best=float(A[i,0]),lam4=float(A[i,2]),D=float(A[i,1]),range=float(A[i,4]),Vp2=float(A[i,5]),gam_std=float(A[i,6]),
       min_lam4_g2_over_D=float((A[:,2]*g*g/A[:,1]).min()),min_literal_lam4Vp2_over_D=float((A[:,2]*A[:,5]/A[:,1]).min()),n_negative=int((A[:,2]<0).sum()),best_converged=c,x=list(map(float,q)))
    if (A[:,2]<0).any(): 
        ng=A[A[:,2]<0]; o['negative_examples']=ng[np.argsort(ng[:,0])[:20]].tolist()
    json.dump(o,open(r'runs/%s_g%g_%s_s%d.json'%(mode,g,obj,seed),'w'),indent=1)
    print(mode,g,obj,'n',o['evaluations'],'rej',rej[0],'best %.5g'%o['best'],'lam4 %.4g D %.4g range %.3g gstd %.3g neg %d ok %s'%(o['lam4'],o['D'],o['range'],o['gam_std'],o['n_negative'],c['ok']),'%.0fs'%(time.time()-t0),flush=True)
