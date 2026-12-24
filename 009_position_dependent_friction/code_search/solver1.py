"""Own solver (breaker). -L in Hermite(v) x Fourier-collocation(x), symmetrised by exp(-V/2).
-L is block tridiagonal: diag n g gam(x), lower -sqrt(n) A, upper +sqrt(n+1) A^T,
A = exp(-V/2) d_x exp(V/2).  Schur complements S_n = n g gam + (n+1) A^T S_{n+1}^-1 A are symmetric positive
definite => Cholesky block elimination, stable.  lam4 from psi1, psi2 only (left vectors by time reversal)."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.linalg import solve_triangular
from scipy.linalg.lapack import dpotrf, dtrtrs
from scipy.linalg.blas import dsyrk
_D={}
def dmat(Nx):
    if Nx not in _D:
        j=np.arange(Nx); d=j[:,None]-j[None,:]
        with np.errstate(divide='ignore',invalid='ignore'):
            D=0.5*(-1.0)**d/np.sin(np.pi*d/Nx)
        D[j,j]=0; _D[Nx]=D
    return _D[Nx]
def grid(Nx): return 2*np.pi*np.arange(Nx)/Nx
def solve(Vf,g,Nx=101,N=60,gamf=None,full=False):
    """returns D, lam4, tail indicator"""
    assert Nx%2==1
    x=grid(Nx); V=Vf(x); V=V-V.min()
    gam=np.ones(Nx) if gamf is None else gamf(x)
    s=np.exp(-V/2); A=s[:,None]*dmat(Nx)/s[None,:]
    s=s/np.linalg.norm(s)
    di=np.arange(Nx)
    W=[None]*(N+1); Ls=[None]*(N+1)     # W_n = chol(S_n)^-1 A ;  S_{n-1} gets n W_n^T W_n
    S=np.zeros((Nx,Nx),order='F'); S[di,di]=N*g*gam
    for n in range(N,-1,-1):
        if n==0: S=np.asfortranarray(S+np.outer(s,s))
        L,info=dpotrf(S,lower=1,clean=1)
        if info: return (np.nan,np.nan,1.0,1.0) if full=='tails' else (np.nan,np.nan,1.0)
        Ls[n]=L
        if n>0:
            w=dtrtrs(L,A,lower=1)[0]; W[n]=w
            S=dsyrk(float(n),w,trans=1,lower=1); S[di,di]+=(n-1)*g*gam
    def inv(b):
        z=[None]*(N+1)
        c=b[N]
        for n in range(N,-1,-1):
            z[n]=dtrtrs(Ls[n],c,lower=1)[0]
            if n>0: c=b[n-1]-np.sqrt(n)*(W[n].T@z[n])
        y=np.zeros_like(b)
        y[0]=dtrtrs(Ls[0],z[0],lower=1,trans=1)[0]; y[0]-=s*(s@y[0])
        for n in range(1,N+1):
            y[n]=dtrtrs(Ls[n],z[n]+np.sqrt(n)*(W[n]@y[n-1]),lower=1,trans=1)[0]
        return y
    sq=np.sqrt(np.arange(1,N+1))[:,None]
    def vm(y):
        r=np.zeros_like(y); r[1:]+=sq*y[:-1]; r[:-1]+=sq*y[1:]; return r
    P=((-1.0)**np.arange(N+1))[:,None]
    b=np.zeros((N+1,Nx)); b[1]=s
    p1=inv(b); D=s@p1[1]
    b=vm(p1); b[0]-=D*s
    p2=inv(b)
    q=-P*p1
    l4=np.sum(q*(vm(p2)-D*p1))
    # tails
    k=max(2,N//12); t=0; tv=tx=0
    for p in (p1,p2):
        nn=np.sum(p*p); tv=max(tv,np.sum(p[-k:]**2)/nn)
        F=np.abs(np.fft.rfft(p,axis=1))**2; m=F.shape[1]; tx=max(tx,F[:,-(m//10):].sum()/F.sum())
    t=max(tv,tx)
    if full=='tails': return D,l4,tv,tx
    if full: return D,l4,t,p1,p2,s
    return D,l4,t
def conv(Vf,g,Nx,N,gamf=None,tol=2e-3,maxit=4,fx=1.35,fn=1.5,cap=(401,900)):
    """refine both truncations together until lam4 is stable; returns dict; ok=False if unresolved"""
    prev=solve(Vf,g,Nx,N,gamf); tab=[(Nx,N,float(prev[0]),float(prev[1]))]
    for _ in range(maxit):
        Nx=min(cap[0],int(Nx*fx)//2*2+1); N=min(cap[1],int(N*fn))
        r=solve(Vf,g,Nx,N,gamf); tab.append((Nx,N,float(r[0]),float(r[1])))
        ok=abs(r[1]-prev[1])<=tol*abs(r[1]) and abs(r[0]-prev[0])<=tol*r[0]
        prev=r
        if ok: return dict(D=float(r[0]),lam4=float(r[1]),ok=True,table=tab)
    return dict(D=float(r[0]),lam4=float(r[1]),ok=False,table=tab)
