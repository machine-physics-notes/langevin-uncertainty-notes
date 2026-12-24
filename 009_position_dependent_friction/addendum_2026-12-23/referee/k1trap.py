# K1: weight and lifetime of the slow (locally trapped) state; and validation of the averaged law incl. trapped part
from spec import *
x=np.linspace(-np.pi,2*np.pi,30001);f=4.87826;U=5.42893*np.cos(x)+.61144*np.cos(2*x)-f*x
i=np.where((U[1:-1]<U[:-2])&(U[1:-1]<U[2:]))[0]+1;j=np.where((U[1:-1]>U[:-2])&(U[1:-1]>U[2:]))[0]+1
print('minima',x[i],'maxima',x[j],'U',U[i],U[j]); print('Gam at min',vm(1.27357,3.03792,.80945)(x[i]))
f2=2.33784;U2=2.09063*np.cos(x)+.41275*np.cos(2*x)-f2*x;print('K2 potential monotone:',np.all(np.diff(U2)<0))
V1=cosV(5.42893,.61144)
for u in (4.6,0.):
  vb,D,e=solve(V1,vm(1.27357,3.03792,.80945),f,u,121,260);print('K1 M=121 N=260 u',u,vb,D,f*D/vb)
