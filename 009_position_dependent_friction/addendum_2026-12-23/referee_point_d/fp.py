import os
os.environ.setdefault("OPENBLAS_NUM_THREADS","4")
import numpy as np
from scipy.special import ive
from scipy.linalg import lu_factor, lu_solve
P=dict(a=[9.86775869743494,0.13861995025980622,-1.0976349463626773],b=[0,4.28511040314833,0.30550038646414723],
 kap=7.088503891193322,x0=1.1043341489136547,g=np.exp(0.704756608473188),f=7.75689094858242)
def Vp(x,p): return sum(-(j+1)*p['a'][j]*np.sin((j+1)*x)+(j+1)*p['b'][j]*np.cos((j+1)*x) for j in range(3))
def V(x,p): return sum(p['a'][j]*np.cos((j+1)*x)+p['b'][j]*np.sin((j+1)*x) for j in range(3))
def Gam(x,p): return p['g']*np.exp(p['kap']*(np.cos(x-p['x0'])-1))/ive(0,p['kap'])
class FP:
    """p = sum c_{n,k} e^{ikx} phi(w)He_n(w)/sqrt(n!), w=(v-u)/s ; block (pairs of n) LU"""
    def __init__(o,p,K,N,u=0.,s=1.,shift=0.,q=0.):
        N+=N%2; o.N,o.K,o.u,o.s=N,K,u,s; M=o.M=2*K+1; o.k=np.arange(-K,K+1)
        ng=8*K+64; xg=2*np.pi*np.arange(ng)/ng
        def toep(h):
            c=np.fft.fft(h)/ng; return c[(o.k[:,None]-o.k[None,:])%ng]
        F=toep(p['f']-Vp(xg,p)); G=toep(Gam(xg,p)); X=np.diag(1j*(o.k+q)); I=np.eye(M)
        def blk(m,n):  # n -> m
            if m==n: return -u*X-n*G-shift*I
            if m==n+1: r=np.sqrt(n+1); return -s*r*X+r/s*F-(u/s)*r*G
            if m==n-1: return -s*np.sqrt(n)*X
            if m==n+2: return np.sqrt((n+1.)*(n+2))*(1/s**2-1)*G
            return np.zeros((M,M),complex)
        def B(i,j): return np.block([[blk(2*i+a,2*j+b) for b in (0,1)] for a in (0,1)])
        J=N//2; o.up=[None]*J; o.lo=[None]*J; o.lu=[None]*J; o.blk=blk
        S=B(J-1,J-1)
        for j in range(J-1,0,-1):
            o.lu[j]=lu_factor(S,check_finite=False); L=B(j,j-1); U=B(j-1,j)
            o.lo[j]=L; o.up[j]=U; D=B(j-1,j-1)
            if j==1 and shift==0 and q==0: D[K,:]=0; D[K,K]=1; U=U.copy(); U[K,:]=0; o.up[j]=U
            S=D-U@lu_solve(o.lu[j],L,check_finite=False)
        o.lu[0]=lu_factor(S)
    def solve(o,r):
        J=o.N//2; r=r.reshape(J,-1).astype(complex).copy()
        for j in range(J-1,0,-1): r[j-1]-=o.up[j]@lu_solve(o.lu[j],r[j])
        x=np.empty_like(r); x[0]=lu_solve(o.lu[0],r[0])
        for j in range(1,J): x[j]=lu_solve(o.lu[j],r[j]-o.lo[j]@x[j-1])
        return x.reshape(o.N,o.M)
    def vmul(o,c):
        n=np.arange(o.N)[:,None]; r=o.u*c
        r[1:]+=o.s*np.sqrt(n[1:])*c[:-1]; r[:-1]+=o.s*np.sqrt(n[1:])*c[1:]; return r
    def vm(o,c): return o.u*c[0,o.K]+o.s*c[1,o.K]
    def run(o):
        r=np.zeros((o.N,o.M),complex); r[0,o.K]=1
        c=o.solve(r); v=o.vm(c).real
        r=-(o.vmul(c)-v*c); r[0,o.K]=0
        h=o.solve(r); D=o.vm(h).real; o.c,o.h=c,h
        return v,D
def Q(p,K,N,u=0.,s=1.):
    v,D=FP(p,K,N,u,s).run(); return v,D,p['f']*D/v
