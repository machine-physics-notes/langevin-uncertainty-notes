from spec import *; from red import R; import red
from scipy.integrate import quad
out=open('run3.txt','w')
def P(*a):
    s=' '.join(map(str,a)); print(s,flush=True); out.write(s+'\n'); out.flush()
# independent quadrature of A,T
for s in (1e-3,.1,1,5,12):
    v=lambda x:np.sqrt(s*s+4*np.sin(x/2)**2)
    A=2*quad(lambda x:(1+.9*np.cos(x))*v(x),0,np.pi,points=[min(3*s,3)],epsabs=1e-13,epsrel=1e-13,limit=500)[0]
    T=2*quad(lambda x:1/v(x),0,np.pi,points=[min(3*s,3),min(30*s,3.1)],epsabs=1e-12,epsrel=1e-12,limit=500)[0]
    a,t=red.run_AT(np.array([s]),1.,.9); P('AT check',s,A,a[0]-A,T,t[0]-T)
r=R(nz=6001); P('q nz=6001',[(F,round(r.drive(F)[2],7)) for F in (12,20)])
Fs=np.arange(5.6,6.4,.05); q=[r.drive(F)[2] for F in Fs]; P('min q',min(q),'at F',Fs[int(np.argmin(q))])
# full 2D solver, g->0 at fixed F (c=F shift; Q is linear-response in g corrections)
for F,Ns in ((12,(40,60)),(20,(40,60))):
    for g in (.4,.2,.1,.05,.025):
        P('full F',F,'g',g,[round(F*g*cum(cos(1),cos(.9,1),g,F*g,N,K,F,2)[0][2]/cum(cos(1),cos(.9,1),g,F*g,N,K,F,2)[0][1],8) for N,K in zip(Ns,(16,24))])
for g in (.2,.1,.05,.025):
    P('full F 6 g',g,[round(6*g*(lambda t:t[2]/t[1])(cum(cos(1),cos(.9,1),g,6*g,N,K,c,2)[0]),7) for N,K,c in ((80,40,4),(140,60,4))])
for g in (.2,.1,.05,.03):
    P('eq V=cos, b=.9, g',g,[(round(t[2]*g,6),round(t[4]*g**3,6)) for t in (cum(cos(1),cos(.9,1),g,0,N,K)[0] for N,K in ((80,40),(140,60)))],'reduced D .154957 Lam4 .284621')
