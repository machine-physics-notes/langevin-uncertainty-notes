from fp import *
import time,json,scipy.sparse.linalg as sla
out={"conv":[],"claims":{}}
def pr(*a):
    print(*a,flush=True)
pr("D1 convergence: u s K N v D Q/2")
for u,s in ((0,1),(4,1.5),(3,1.3)):
  for K,N in ((60,300),(90,300),(120,300),(60,400),(90,400),(120,440),(90,200),(120,560)):
    r=[float(z) for z in Q(P,K,N,u,s)]; out["conv"].append([u,s,K,N]+r); pr(u,s,K,N,*["%.7f"%z for z in r])
def cl(name,**kw):
    p=dict(P,**kw); L=[]
    for u,s,K,N in ((0,1,70,300),(0,1,100,440),(4,1.5,70,260),(4,1.5,100,400)):
        r=[float(z) for z in Q(p,K,N,u,s)]; L.append([u,s,K,N]+r); pr(name,u,s,K,N,*["%.7f"%z for z in r])
    out["claims"][name]=L
g,kap,x0=P['g'],P['kap'],P['x0']
cl("D3 const",kap=0.); cl("D4 kap/2",kap=kap/2); cl("D5 2g",g=2*g)
cl("D6 +0.15",x0=x0+.15); cl("D6 -0.3",x0=x0-.3)
cl("extra x0-0.15",x0=x0-.15); cl("extra x0+0.3",x0=x0+.3); cl("extra g/2",g=g/2); cl("extra 4g",g=4*g)
pr("spectrum at q=0 (sigma=.03) and slow modes")
for u,s,K,N in ((4,1.5,60,240),(4,1.5,80,320),(0,1,80,320)):
    o=FP(P,K,N,u,s,shift=0.03)
    op=sla.LinearOperator((o.N*o.M,)*2,matvec=lambda b:o.solve(b).ravel(),dtype=complex)
    w=sla.eigs(op,k=14,ncv=60,return_eigenvectors=False); lam=.03+1/w; lam=lam[np.argsort(-lam.real)]
    pr(u,s,K,N,np.round(lam,5)); out["spec_%g_%d"%(u,K)]=[[float(z.real),float(z.imag)] for z in lam]
json.dump(out,open("det.json","w"),indent=1)
