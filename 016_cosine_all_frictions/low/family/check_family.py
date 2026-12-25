"""floating point: test each step of the family proof against the independent solver of note 008. usage check_family.py file.jsonl index g M K"""
import sys, json; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/../../note008')
import numpy as np, scipy.sparse as sp; from k4 import K4; from scipy.special import iv
C=[json.loads(l) for l in open(sys.argv[1])][int(sys.argv[2])]; g=float(sys.argv[3]); M,K=int(sys.argv[4]),int(sys.argv[5]); al=(C['lo']+C['hi'])/2; g1=C['g1']; t=g/g1; b=C['b']
I0=iv(0,al); S=K4(M,K); D,l4,bad=S.solve([(al,0.)],g); L2,L4=g*D,g**3*l4
n=4*M+8; x=2*np.pi*(np.arange(n)+.5)/n; dx=x[1]-x[0]; v=np.linspace(-9,9,8001); dv=v[1]-v[0]; H=np.zeros((K,len(v))); H[0]=np.exp(-v*v/4)/(2*np.pi)**.25; H[1]=v*H[0]
for m in range(1,K-1): H[m+1]=(v*H[m]-np.sqrt(m)*H[m-1])/np.sqrt(m+1)
sq=np.exp(-al*np.cos(x)/2)/np.sqrt(2*np.pi*I0); w=sq**2; G=np.exp(-v*v/4)/(2*np.pi)**.25; V=v[:,None]; E=V**2/2+al*np.cos(x); F=np.exp(1j*np.outer(x,S.k))/np.sqrt(2*np.pi)
raw=lambda f:((H@(f*G[:,None]*sq*dv))@F.conj()*dx).ravel(); ph=S.Om.conj()@raw(1+0*E); P=lambda f:raw(f)/ph
N=np.repeat(np.arange(K),S.nk); ip=lambda p,q:(p.conj()@q).real; DD=lambda p,q:(N*(p.conj()*q)).sum().real; sm=lambda p:(np.where(N>0,abs(p)**2/np.maximum(N,1),0)).sum(); vm=lambda f:S.vmul@f
phi=S.phi*g; e1=np.where(N%2==0,phi,0); o1=phi-e1; vv=P(V+0*E)
q0=np.sqrt(2*al*(1-b)); q=np.sqrt(np.maximum(2*(E-b*al),q0**2)); p=P(np.sign(V)*C['c']*(q-q0)); p3=P(np.sign(V)*(q**3-q0**3)); Hh=C['eta1']*p+C['eta2']*p3
He3=V**3-3*V; He5=V**5-10*V**3+15*V; P3=P(C['ga'][0]*He3+C['ga'][1]*He3*np.cos(x)+C['ga'][2]*He5+0*E); chi0=C['a1']*E+C['a2']*E**2
chi=P(chi0); chib=ip(S.Om*ph/abs(ph)*0+P(1+0*E),chi); chi=chi-chib*P(1+0*E); s=C['S']-chib; Q=P(V*chi0-C['S']*V)-C['Ls']*P3
ne=C['K']//2; sn=np.sin(np.outer(np.arange(1,C['M']+1),x)); fun=lambda c:sum(np.outer(H[2*i]/G,np.array(c[i])@sn) for i in range(ne)); et,et1=P(fun(C['e'])),P(fun(C['e1']))
dX=sp.diags(1j*S.k); Vp=S.dV([(al,0.)]); Am=(sp.kron(S.up,dX+Vp/2)-sp.kron(S.dn,-dX+Vp/2)).tocsr(); q2=Q+Am@et/g1; q1=vv+Am@et1/g1
print('A %.5f g %g bad %.1e Lam2 %.6f <= %.6f <= Lbar %.6f   true Lam4 %.6f'%(al,g,bad,L2,sm(q1)+t*t*DD(et1,et1),C['Lb'],L4))
d=o1-p; vp=ip(vv,p); comp=lambda f,m:(F@(f.reshape(K,-1)[m]*ph)).real/sq       # x-function multiplying h_m
print('Pi(v delta) = (Lam2-<v,p>) I0 e^{A cos x}: error %.1e'%abs(comp(d,1)-(L2-vp)*I0*np.exp(al*np.cos(x))).max(),'| <delta,Q> %.7f = %.7f'%(ip(d,Q),ip(d,q2)+t*DD(e1,et)))
s2=comp(vm(e1),1); ke=np.fft.fftfreq(n,1/n); hat=np.fft.fft(s2); R1=np.fft.ifft(np.where(ke!=0,hat/np.where(ke!=0,1j*ke,1),0)).real; k=np.arange(1,30)[:,None]
om=I0*np.exp(al*np.cos(x))*((2*(-1.)**k*iv(k,al)/I0/k**2*np.cos(k*x)).sum(0)+C['chat']); G0=(om*(w-L2/2/np.pi)).sum()*dx; X1=P(al*np.sin(x)*om*(V**2/2)); print('<R1> %.8f = %.8f, G0 %.4f'%((R1*w).sum()*dx,g*G0+DD(e1,X1),G0))
res=vm(e1)-P(V*s2); print('|v e1 - v s2|_*^2 %.3e <= |De1|^2 %.3e'%(sm(res),DD(e1,e1)))
e_=chi-g*P(R1+0*E); LA=2*ip(vm(o1),e_)-2*L2*ip(P(1+0*E),e_)-DD(e_,e_)-sm(vm(e1)+Am@e_/g)+L2*(ip(e1,e1)-ip(o1,o1))
from vcell import cell; r=cell(C,al,al,g1,True); f=lambda z:float(r[z].mid()) if not isinstance(r[z],list) else [float(y.mid()) for y in r[z]]
l=f('l'); X2=L2-l; ep=f('ep'); DDd=X2-DD(e1,e1); dH=f('u2H')
mid=2*ip(vm(p),chi)-f('Dch')+2*s*ep[0]-f('c3')-l*(l*l*I0**2+f('pp')+f('r2')/C['beta'])+f('co')*DDd+2*ip(d,q2)+f('ce')*DD(e1,e1)+2*t*DD(e1,et)-(g*C['Lb'])**2*f('nom2')/C['beta2']
print('chain: %.6f >= %.6f >= %.6f >= %.6f (cert at centre), cell bound %.6f'%(L4,LA,mid,f('val'),C['bound']),' p2: solver %.6f arb %.6f | s %.6f %.6f'%(ip(p,p),f('p2'),s,f('s')))
