"""Referee 4, own solver. Symmetrised (f = F/sqrt(w)), complex Fourier |k|<=M, Hermite 0..N, dense block elimination from the top level. l4 = <v phi3> directly (three solves)."""
import numpy as np
from scipy.special import ive
def solve(A,g,M,N):
    k=np.arange(-M,M+1); n=len(k); E=np.eye(n); sh=lambda s:np.diag(np.ones(n-abs(s)),s)
    sn=(sh(-1)-sh(1))/2j                                   # multiplication by sin x: e^{ikx} -> (e^{i(k+1)x}-e^{i(k-1)x})/2i ; row = output
    up=np.diag(1j*k)-A/2*sn; dn=np.diag(1j*k)+A/2*sn       # level n-1 -> n : sqrt(n) up ; n+1 -> n : sqrt(n+1) dn
    X=[None]*(N+1); X[N]=np.linalg.inv(g*N*E)
    for m in range(N-1,-1,-1):
        S=g*m*E-(m+1)*dn@X[m+1]@up
        X[m]=np.linalg.inv(S) if m else np.linalg.pinv(S,rcond=1e-9)
    # sqrt(w) coefficients: exp(-A cos x/2)/sqrt(2 pi I0) in basis e^{ikx}/sqrt(2pi)
    x=2*np.pi*np.arange(512)/512; s=np.exp(-A*np.cos(x)/2); s/=np.sqrt((s*s).mean()*2*np.pi); om=np.array([(s*np.exp(-1j*q*x)).mean()*np.sqrt(2*np.pi) for q in k])
    def res(h):
        h=h.copy(); y=[None]*(N+1); c=h[N]
        for m in range(N,-1,-1):
            y[m]=c
            if m: c=h[m-1]+np.sqrt(m)*dn@(X[m]@c)
        f=np.zeros_like(h); f[0]=X[0]@y[0]
        f[0]-=om*(om.conj()@f[0])
        for m in range(1,N+1): f[m]=X[m]@(y[m]+np.sqrt(m)*up@f[m-1])
        return f
    r=np.sqrt(np.arange(1,N+1))[:,None]
    def vm(f): o=np.zeros_like(f); o[1:]+=r*f[:-1]; o[:-1]+=r*f[1:]; return o
    one=np.zeros((N+1,n),complex); one[0]=om; ip=lambda a,b:(a.conj()*b).sum().real
    p1=res(vm(one)); D=ip(one,vm(p1)); p2=res(vm(p1)-D*one); p3=res(vm(p2)-D*p1); return g*D,g**3*ip(one,vm(p3)),p1,p2
if __name__=='__main__':
    import sys,time
    for a in sys.argv[1:]:
        A,g,M,N=a.split(','); t=time.time(); r=solve(float(A),float(g),int(M),int(N)); print(a,'gD %.10f g3l4 %.10f'%r[:2],round(time.time()-t,1),'s',flush=True)
