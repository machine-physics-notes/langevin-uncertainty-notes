# referee's own solver: complex Fourier x Hermite, ground-state transformed (plain l2 inner products), l4 = <v phi3> directly by three solves
import numpy as np, scipy.sparse as sp, sys
from scipy.sparse.linalg import splu
def l4(A,g,K=30,N=80):
    k=np.arange(-K,K+1); m=len(k)
    d=sp.diags(1j*k); e=sp.diags([np.ones(m-1),-np.ones(m-1)],[-1,1])/(2j)   # sin x: e^{ikx}->(e^{i(k+1)x}-e^{i(k-1)x})/2i
    a=sp.diags(np.sqrt(np.arange(1,N+1.)),1); ad=a.T                          # a h_n=sqrt n h_{n-1}
    I=sp.eye(m); v=sp.kron(a+ad,I).tocsc()
    L=(sp.kron(ad,d-A/2*e)+sp.kron(a,d+A/2*e)-g*sp.kron(ad@a,I)).tocsc()
    # f*sqrt(w): sqrt(w) = exp(-A cos x/2) Fourier coefs
    x=np.arange(1024)*2*np.pi/1024; s=np.exp(-A*np.cos(x)/2); s/=np.sqrt((s**2).mean()); c=np.fft.fft(s)/1024; w0=np.zeros(m*(N+1),complex); w0[:m]=c[k%1024]
    w0/=np.linalg.norm(w0); j=K; # bordered solve
    B=sp.bmat([[-L,w0[:,None]],[w0.conj()[None],None]]).tocsc(); lu=splu(B)
    G=lambda h: lu.solve(np.append(h,0))[:-1]
    p1=G(v@w0); D=np.vdot(w0,v@p1).real; p2=G(v@p1-D*w0); l3=np.vdot(w0,v@p2); p3=G(v@p2-D*p1-l3*w0)
    return D,np.vdot(w0,v@p3).real
if __name__=='__main__':
    for A,g,K,N in [(1,.2,40,300),(1,.2,50,420),(1,5,24,40),(1,5,30,60),(1,50,24,30),(2.5,6,36,50),(2.5,6,44,70),(.3,1,24,80),(.3,1,30,120),(.3,.2,40,300),(.3,.2,50,420),(1,1e3,24,20),(0,1,10,30)]:
        D,l=l4(A,g,K,N); print(A,g,K,N,'gD',g*D,'l4',l,'g l4',g*l,'g3 l4',g**3*l)
    print('monotone? A=1'); 
    for g in (4.9,5,6,8,10,20,50,100,1000): print(g,g*l4(1,g,24,40)[1])
