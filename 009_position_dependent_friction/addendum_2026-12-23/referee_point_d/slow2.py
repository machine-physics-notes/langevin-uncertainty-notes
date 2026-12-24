from fp import *
import scipy.sparse.linalg as sla
for nm,dx in (("d",0.),("x0+.15",.15),("x0-.3",-.3)):
  p=dict(P,x0=P['x0']+dx); print(nm,"Gam(5.938)",Gam(5.93783,p))
  for u,s,K,N in ((4,1.5,60,240),(4,1.5,90,360),(3,1.3,80,300)):
    sh=0.004
    o=FP(p,K,N,u,s,shift=sh)
    op=sla.LinearOperator((o.N*o.M,)*2,matvec=lambda b:o.solve(b).ravel(),dtype=complex)
    w=sla.eigs(op,k=5,ncv=40,return_eigenvectors=False); lam=sh+1/w; lam=lam[np.argsort(-lam.real)]
    l1=lam[1].real; o=FP(p,K,N,u,s); v,D=o.run(); r=o.vmul(o.c)-v*o.c; R=abs(l1)*.5; A=0
    for j in range(6):
        e=np.exp(2j*np.pi*(j+.5)/6); q=FP(p,K,N,u,s,shift=l1+R*e); A+=q.vm(-q.solve(r))*R*e/6
    print(nm,u,s,K,N,"v,D",v,D,"lam",np.round(lam,5),"slow part of D",A.real/abs(l1),flush=True)
