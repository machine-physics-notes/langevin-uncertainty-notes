from fp import *
import time
p=P; x=np.linspace(0,2*np.pi,200001); F=p['f']-Vp(x,p)
z=x[:-1][np.diff(np.sign(F))!=0]
print("zeros of F",z,"slope",np.sign(np.gradient(F,x)[np.searchsorted(x,z)]))
print("Fmin/max",F.min(),F.max(),"Gam min/max",Gam(x,p).min(),Gam(x,p).max(),"mean",Gam(x[:-1],p).mean())
U=V(x,p)-p['f']*x
for a in z: print(a,"U",np.interp(a,x,U),"U(+2pi)",np.interp(a,x,U)-2*np.pi*p['f'],"Gam",Gam(a,p))
for u,s in ((0,1),(4,1.5),(5,2)):
  for K,N in ((40,100),(60,200),(80,300)):
    t=time.time(); print(u,s,K,N,Q(p,K,N,u,s),round(time.time()-t,1),flush=True)
