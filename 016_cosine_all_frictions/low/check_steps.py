"""floating point: test every step of the proof against the independent spectral solver of note 008 (k4.py). usage check_steps.py cert.json g M K"""
import sys, json; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/../note008')
import numpy as np; from k4 import K4; from scipy.special import iv
from fractions import Fraction as Fr
C=json.load(open(sys.argv[1])); g=float(sys.argv[2]); M,K=int(sys.argv[3]),int(sys.argv[4]); g1=float(Fr(C['g1'])); t=g/g1; q4=C['den4']
s_,be,b2,c,a,ch,Lb=[C[k]/q4 for k in ('s','beta','beta2','c','a','chat','Lbar')]
I0=iv(0,1.); Z=np.sqrt(2*np.pi)*2*np.pi*I0; Eb=.5-iv(1,1.)/I0
S=K4(M,K); D,l4,bad=S.solve([(1.,0.)],g); L2,L4=g*D,g**3*l4
n=4*M+8; x=2*np.pi*(np.arange(n)+.5)/n; dx=x[1]-x[0]; v=np.linspace(-9,9,8001); dv=v[1]-v[0]
H=np.zeros((K,len(v))); H[0]=np.exp(-v*v/4)/(2*np.pi)**.25; H[1]=v*H[0]
for m in range(1,K-1): H[m+1]=(v*H[m]-np.sqrt(m)*H[m-1])/np.sqrt(m+1)
sq=np.exp(-np.cos(x)/2)/np.sqrt(2*np.pi*I0); G=np.exp(-v*v/4)/(2*np.pi)**.25; V=v[:,None]; E=V**2/2+np.cos(x); F=np.exp(1j*np.outer(x,S.k))/np.sqrt(2*np.pi)
raw=lambda f:((H@(f*G[:,None]*sq*dv))@F.conj()*dx).ravel()
ph=S.Om.conj()@raw(1+0*E); P=lambda f:raw(f)/ph
N=np.repeat(np.arange(K),S.nk); ev=N%2==0; ip=lambda p,q:(p.conj()@q).real; lam=np.sqrt(N)
DD=lambda p,q:(N*(p.conj()*q)).sum().real                  # <Dp,Dq>
sm=lambda p:np.where(N>0,abs(p)**2/np.maximum(N,1),0).sum() # |.|_*^2
star=lambda q,p:0
phi=S.phi*g; e1=np.where(ev,phi,0); o1=np.where(ev,0,phi); vm=lambda f:S.vmul@f
p=P(np.sign(V)*c*np.maximum(E-1,0)); chi=P(a*(E-Eb)); vv=P(V+0*E); Q=P(a*V*(E-Eb)-s_*V)
NE=C['K']//2; ce=[np.array(C[k]).reshape(NE,C['M'])/C['den'] for k in ('e','e1')]; sn=np.sin(np.outer(np.arange(1,C['M']+1),x))
fun=lambda c_:sum(np.outer(H[2*i]/G,c_[i]@sn) for i in range(NE))
et,et1=P(fun(ce[0])),P(fun(ce[1]))
import scipy.sparse as sp
dX=sp.diags(1j*S.k); Vp=S.dV([(1.,0.)]); A=(sp.kron(S.up,dX+Vp/2)-sp.kron(S.dn,-dX+Vp/2)).tocsr()
q2=Q+A@et/g1; q1=vv+A@et1/g1                                # D* u = q, <D f,u> = <f,q>, |u|^2=|q|_*^2
d=o1-p; vp=ip(vv,p)
from scipy.special import erfc
xx=2*np.pi*(np.arange(4096)+.5)/4096; vz=2*abs(np.sin(xx/2)); BB=(np.exp(-np.cos(xx))/I0/4096*(2*vz*np.exp(-vz**2/2)/np.sqrt(2*np.pi)+erfc(vz/2**.5))).sum()
l=2*vp-c*c*BB; X2=DD(d,d)+DD(e1,e1)+c*c*BB-DD(p,p); DDd=L2-l-DD(e1,e1)       # exact |Dp|^2: its Hermite series converges only like K^-1/2 (jump of Dp at the separatrix)
print('g',g,'g1',g1,'solver bad',bad,'Lam2',L2,'Lam4',L4)
print('Lam2 <= cert   ',L2,'<=',sm(q1)+t*t*DD(et1,et1))
print('Lam2 = l+|X|^2 ',L2,l+X2,'')
print('<delta,v>      ',ip(d,vv),L2-vp)
print('<delta,Q>      ',ip(d,Q),'=',ip(d,q2)+t*DD(e1,et))
rho=(F@e1.reshape(K,-1)[0]*np.conj(ph)*0+F@(e1.reshape(K,-1)[0])).real; 
# fix the phase: functions are real after multiplication by ph
r1=(F@(e1.reshape(K,-1)[0]*ph)); print('   phase check imag/real',abs(r1.imag).max()/abs(r1.real).max()); r1=r1.real/sq
ke=np.fft.fftfreq(n,1/n); hat=np.fft.fft(r1); R1h=np.where(ke!=0,hat/np.where(ke!=0,1j*ke,1),0); R1=np.fft.ifft(R1h).real; w=sq**2
I=(R1*w).sum()*dx; k=np.arange(1,30)[:,None]; f=2*(-1.)**k*iv(k,1.)/I0/k**2; W=(f*np.cos(k*x)).sum(0)+ch; dW=-(f*k*np.sin(k*x)).sum(0)
om=I0*np.exp(np.cos(x))*W; dom=I0*np.exp(np.cos(x))*(dW-np.sin(x)*W); G0=(om*(w-L2/2/np.pi)).sum()*dx
print('<R1>           ',I,'=',g*G0-DD(e1,P(0*E+V**2/2*dom)),' G0>=0:',G0)
eperp=np.where(N==0,0,e1); kapr=sm(vm(eperp))/DD(e1,e1); print('kappa ratio    ',kapr,'<= 1.7')
et_=chi-g*P(R1+0*E); LA=2*ip(vm(o1)-L2*S.Om*0,et_)-2*L2*ip(P(1+0*E),et_)-DD(et_,et_)-sm(vm(e1)+A@et_/g)+L2*(ip(e1,e1)-ip(o1,o1))
print('Lemma A        ',L4,'>=',LA,' | -g R1 step: |v(1-Pi)e1|_*^2',sm(vm(eperp)),'direct',sm(vm(e1)+A@et_/g))
p2=ip(p,p); k0=(1+1/be)*p2; co=2*s_-k0-Lb*(1+be); cE=2*s_-k0-1.7-b2; w2=(dom**2*w).sum()*dx
mid=2*a*(3-Eb)*vp-a*a+2*s_*(l-vp)-l*k0+co*DDd+2*ip(d,q2)+cE*DD(e1,e1)+2*t*DD(e1,et)-(g*Lb)**2*w2/b2
fin=2*a*(3-Eb)*vp-a*a+2*s_*(l-vp)-l*k0-sm(q2)/co-t*t*DD(et,et)/cE-(g*Lb)**2*w2/b2
print('chain          ',L4,'>=',LA,'>=',mid,'>=',fin)
print('components: u2 %.8f De2 %.8f p2 %.8f vp %.8f l %.8f co %.6f ce %.6f w2 %.8f C0 %.8f'%(sm(q2),DD(et,et),p2,vp,l,co,cE,w2,2*a*(3-Eb)*vp-a*a+2*s_*(l-vp)-l*k0))
