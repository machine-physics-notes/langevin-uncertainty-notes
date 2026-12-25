"""Design with the sharpened Step 5 (level 1 of phi2 is known from the flux lemma)."""
from fdesign import *
def Copt(L):   # rows n=3,5,7..  weights t3,t5,t7
    best=None
    for t3 in np.linspace(.5,1.3,81):
        for t5 in np.linspace(.2,1.2,51):
            c=max((1+t3)/2-L/2,(1+1/t3)/3+(1+t5)/4-L/4,(1+1/t5)/5+1/3-L/6)
            if best is None or c<best[0]: best=(c,t3,t5)
    return best
def ks(A,n=4000):
    x=(np.arange(n)+.5)*np.pi/n; dx=np.pi/n; I0=iv(0,A); Z=2*np.pi*I0; eV=np.exp(A*np.cos(x)); K=np.cumsum(I0-1/eV)*dx-(I0-1/eV)*dx/2; P=np.cumsum(K)*dx-K*dx/2
    a=A*A*np.sin(x)**2*eV; c=-(P*a).sum()/a.sum(); P=P+c; k1=np.sqrt(2/Z*(P*P*a).sum()*dx)
    return dict(c=c,k1=k1,Ph1=2/Z*(P*I0*eV).sum()*dx,Ph0=2/Z*P.sum()*dx,KK=2/Z*(eV*K*K).sum()*dx)
def bound2(s,p,g,eta,C,k,th,full=False):
    X=s.ints(p); gD=s.Lam+eta; d=X['d1']+gD*X['d2']; kk=C+th-gD; st=min(d/kk,np.sqrt(eta)); m=g*gD*k['k1']
    e0=m*m/th+g*g*gD*(2*(gD*k['Ph1']-k['Ph0'])-gD*k['KK'])
    v=2*X['wF']-X['en']-2*gD*X['mean']-gD*s.F2-2*gD*p[7]*eta-(C+th)*eta-2*d*st+kk*st*st-e0
    return (v,X,d,st,e0) if full else v
def design2(A,g,eta,p0=P1,ths=(.02,.05)):
    s=Fam(A); k=ks(A); C=Copt(s.Lam); best=None
    for th in ths:
        r=minimize(lambda p:-bound2(s,p,g,eta,C[0],k,th) if p[5]>0.02 and p[9]>.02 else 1,p0,method='Nelder-Mead',options=dict(maxiter=5000,maxfev=5000,xatol=1e-4,fatol=1e-7,adaptive=True))
        if best is None or -r.fun>best[0]: best=(-r.fun,r.x,th,C); p0=r.x
    return s,best,k
def one(a):
    A,g=a; gD,l4,bad=gDf(A,g); s,b,k=design2(A,g,gD-Fam(A).Lam+1e-4); return A,g,gD,l4,s.Lam,s.Lam4,b,k,bound2(s,b[1],g,gD-s.Lam+1e-4,b[3][0],k,b[2],True)[2:]
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(4) as ex:
        for A,g,gD,l4,L,L4,b,k,x in ex.map(one,[(A,g) for A in (.5,.75,1.,1.25,1.5,1.75,2.) for g in (.2,.1,.05)]):
            print('A',A,'g',g,'gD %.5f g3l4 %.5f Lam %.5f Lam4 %.5f'%(gD,l4,L,L4),'eta %.4f LB %.5f th %.2f C %.3f'%(gD-L,b[0],b[2],b[3][0]),'d %.3f s %.3f e0 %.5f'%x,{a:round(float(z),3) for a,z in k.items()},np.round(b[1],3).tolist(),flush=True)
