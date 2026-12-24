"""reduced process, random+DE: (a) check G>=0 theorem and Lam4>0 for random V,gam; (b) driven q(F) with gam(x)"""
import sys,json; sys.path.insert(0,r'.')
from reduced import *
from scipy.optimize import differential_evolution
n=300; x=(np.arange(n)+.5)*L/n
def four(a,b): return sum(a[i]*np.cos((i+1)*x)+b[i]*np.sin((i+1)*x) for i in range(len(a)))
def unpack(q):
    V=four(q[:3],q[3:6]); V=V-V.min(); V=V/max(V.max(),1e-9)*np.exp(q[14])
    lg=four(q[6:10],q[10:14]); lg=(lg-lg.min())/max(np.ptp(lg),1e-9)*q[15]; return V,np.exp(lg)
bd=[(-1,1)]*14+[(np.log(.1),np.log(5)),(0,np.log(1000))]
def minG(V,gam,nE=600,Emax=40.):
    V=V-V.min();U=V.max();dx=L/n;y=np.linspace(0,1,nE+1);em=Emax*((y[1:]+y[:-1])/2)**4;de=np.diff(Emax*y**4)
    s=newt(U+em[:,None]-V);J=(gam*s).sum(1)*dx;T=(1/s).sum(1)*dx;w=np.exp(-U-em);Z=np.sqrt(2*np.pi)*np.exp(-V).sum()*dx
    a=L*L*w/J*de; L2=2/Z*a.sum(); G=np.cumsum((a-L2*T*w*de)[::-1])[::-1]; return (G/(w)).min()
def o1(q):
    V,g=unpack(q); a=lam_quad(V,g,nE=250,nt=50); return a[1]/a[0]**3
def o2(q):
    V,g=unpack(q); a=lam_quad(V,g,nE=250,nt=50); return a[1]/a[0]**3/np.ptp(V)**2
def driven(V,gam,F,nE=4000,Emax=None,vel=newt):
    """reduced driven process: q = F Delta/Lam1 by direct 1D quadrature: Delta=E_F(chi), flux of chi by integration"""
    V=V-V.min();U=V.max();dx=L/len(V);Emax=Emax or (F*3/max(gam.mean(),1e-9)**.5+9)**2
    y=np.linspace(0,1,nE+1);em=Emax*((y[1:]+y[:-1])/2)**4;de=np.diff(Emax*y**4)
    s=vel(U+em[:,None]-V);J=(gam*s).sum(1)*dx;T=(1/s).sum(1)*dx
    dp=L*de/J;p=np.cumsum(dp)-dp/2
    lw=-(U+em); sh=(lw+F*p).max()
    P=np.concatenate([-p[::-1],p]); lW=np.concatenate([lw[::-1],lw]); JJ=np.concatenate([J[::-1],J]);TT=np.concatenate([T[::-1],T]);DP=np.concatenate([dp[::-1],dp])
    ee=lW+F*P-sh; ok_=ee>-60; P,TT,JJ,DP,ee=P[ok_],TT[ok_],JJ[ok_],DP[ok_],ee[ok_]
    e=np.exp(ee); c=L*e; mdp=TT*JJ/L*e*DP
    Zt=np.sqrt(2*np.pi)*(np.exp(-V)*erf(np.sqrt(np.maximum(U-V,0)))).sum()*dx*np.exp(-sh)
    Z=mdp.sum()+Zt; r=L*L/(TT*JJ); rb=(r*mdp).sum()/Z; lam1=F*rb
    # -A p = f - F r exactly, chi = p + psi, -A psi = F(r-<r>): variance rate = E(p)+2<p,F(r-rb)>+E(psi)
    def dirich(srcden,atom):
        s_=srcden*mdp; k=int((P<0).sum()); l=np.cumsum(s_)-s_/2; rr=np.cumsum(s_[::-1])[::-1]-s_/2
        fl=np.where(np.arange(len(P))<k,l,-rr); return (fl**2/c*DP).sum()/Z
    Delta=rb+2*F*(P*(r-rb)*mdp).sum()/Z+dirich(F*(r-rb),-F*rb*Zt)
    trap=0
    for (a,b,cl,par) in tree(V):
        if b-a<1e-12: continue
        nt=100;yy=(np.arange(nt)+.5)/nt;h=b-a;E=a+h*yy*yy*(3-2*yy);dE=h*6*yy*(1-yy)/nt
        d=E[:,None]-V[cl][None,:];Jb=2*(gam[cl]*np.sqrt(2*np.maximum(d,0))).sum(1)*dx
        Mb=(np.exp(-V[cl])*cdf(np.maximum(d,0),newt)).sum(1)*dx;ok=Jb>0
        trap+=(Mb[ok]**2*np.exp(E[ok])/Jb[ok]*dE[ok]).sum()
    Delta+=lam1**2*trap*np.exp(-sh)/Z
    return F*Delta/lam1,lam1,Delta
if __name__=='__main__':
    rng=np.random.default_rng(1); lo=np.array(bd)[:,0];hi=np.array(bd)[:,1]
    R=[]; 
    for i in range(3000):
        q=lo+(hi-lo)*rng.random(16);V,g=unpack(q);a=lam_quad(V,g,nE=250,nt=50);R.append((a[1]/a[0]**3,minG(V,g),a[1]/a[0]**3/np.ptp(V)**2, bool((np.diff(a[4])<0).any())))
    R=np.array(R);out=dict(random=dict(n=3000,min_Lam4_over_Lam2cubed=float(R[:,0].min()),min_G=float(R[:,1].min()),min_over_range2=float(R[:,2].min()),share_with_r_nonmonotone=float(R[:,3].mean())))
    print(out,flush=True)
    for nm,o in (('Lam4/Lam2^3',o1),('Lam4/Lam2^3/range^2',o2)):
        r=differential_evolution(o,bd,maxiter=80,popsize=6,seed=3,tol=1e-8,polish=False)
        V,g=unpack(r.x);a=lam_quad(V,g,nE=1200);out[nm]=dict(evals=int(r.nfev),best=float(r.fun),recheck_Lam4=float(a[1]),Lam2=float(a[0]),range=float(np.ptp(V)),contrast=float(g.max()/g.min()),x=list(map(float,r.x)));print(nm,out[nm],flush=True)
    c=np.cos(x);out['driven']=[]
    print('driven control gam=1 cos F=.5,1,2 (ref 1.28222 2.26086 8.358):',[float(driven(c,1+0*x,F)[0]) for F in (.5,1,2)])
    out['driven_control']=[float(driven(c,1+0*x,F)[0]) for F in (.5,1,2)]
    for U in (.1,.3,1.):
      for al in (.9,-.9,0):
        g=1+al*c
        for F in (.3,1,2,3,4,6,8,12):
            q,l1,De=driven(U*c,g,F); out['driven'].append(dict(V='%g cos x'%U,gam='1+%g cos x'%al,F=F,q=float(q),pred_large_F=1-4*(U*al/2)/F**2))
        print(U,al,[(d['F'],round(d['q'],5),round(d['pred_large_F'],5)) for d in out['driven'][-8:]],flush=True)
    json.dump(out,open(r'c_red_opt.json','w'),indent=1)
