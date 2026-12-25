"""Referee 3's own solver. Position by spectral collocation (odd nx), velocity by Hermite functions; block elimination in the Hermite index (continued fraction).
u = e^{-V/2} h; (L u)_n = sqrt(n) B u_{n-1} - sqrt(n+1) B^T u_{n+1} - g n u_n,  B = e^{-V/2} d e^{V/2}  (B e^{-V/2} = 0 exactly, so equilibrium is exact on the grid)."""
import numpy as np, scipy.linalg as sl
class Pot:
    def __init__(s,ab): s.ab=ab; s.L=2*np.pi
    def pot(s,x): return sum(a*np.cos(m*x)+b*np.sin(m*x) for m,(a,b) in enumerate(s.ab,1))
    def d(s,x): return sum(-m*a*np.sin(m*x)+m*b*np.cos(m*x) for m,(a,b) in enumerate(s.ab,1))
class Sol:
    def __init__(s,pot,g,nx,K,store=np.float64):
        s.g,s.nx,s.K,s.p=g,nx,K,pot; x=2*np.pi*np.arange(nx)/nx; s.x=x; U=pot.pot(x); s.U=U
        j=np.arange(nx); dd=j[:,None]-j[None]
        with np.errstate(all='ignore'): d=np.where(dd==0,0.,.5*(-1.)**dd/np.sin(np.pi*dd/nx))
        h=np.exp(U/2); B=d*h[None]/h[:,None]; s.B=B; s.h=h
        s.w0=np.exp(-U/2); s.w0/=np.linalg.norm(s.w0)          # norm = sum over grid of u^2 (mu-normalised)
        lam,Q=np.linalg.eigh(B.T@B); lam=np.maximum(lam,0); n=K
        S=(Q*(g*n/2+np.sqrt((g*n)**2/4+n*lam+1e-30)))@Q.T       # closure for S_K
        s.I=np.empty((K,nx,nx),store); I=np.linalg.inv(S)
        for n in range(K-1,0,-1):
            S=(n+1)*(B.T@(I@B)); S[np.diag_indices(nx)]+=g*n; S=(S+S.T)/2
            I=sl.lapack.dpotri(sl.lapack.dpotrf(S,lower=1)[0],lower=1)[0]; I=np.tril(I)+np.tril(I,-1).T; s.I[n]=I
        S0=B.T@(I@B); S0=(S0+S0.T)/2+np.outer(s.w0,s.w0); s.S0=sl.cho_factor(S0)
    def solve(s,f):                                             # -L u = f, f_0 orthogonal to w0; returns mean-zero u
        K=s.K; ft=f.copy(); r=np.arange(K+1)**.5
        for n in range(K-1,0,-1): ft[n-1]-=r[n]*(s.B.T@(s.I[n]@ft[n]))
        u=np.empty_like(f); u[0]=sl.cho_solve(s.S0,ft[0]); u[0]-=s.w0*(s.w0@u[0])
        for n in range(1,K): u[n]=s.I[n]@(ft[n]+r[n]*(s.B@u[n-1]))
        return u
    def vm(s,f):
        r=np.arange(s.K)**.5; out=np.zeros_like(f); out[1:]+=r[1:,None]*f[:-1]; out[:-1]+=r[1:,None]*f[1:]; return out
    def run(s,third=False):
        K=s.K; Om=np.zeros((K,s.nx)); Om[0]=s.w0; vO=s.vm(Om); sg=((-1.)**np.arange(K))[:,None]
        p1=s.solve(vO); D=(vO*p1).sum(); psi=s.vm(p1)-D*Om; p2=s.solve(psi)
        l4=(sg*psi*p2).sum()+D*(sg*p1*p1).sum(); s.p1,s.p2,s.D,s.l4,s.Om=p1,p2,D,l4,Om
        s.odd3=(vO*p2).sum()
        if third: p3=s.solve(s.vm(p2)-D*p1); s.l4b=(vO*p3).sum()
        s.tail=abs(p1[-3:]).max()/abs(p1).max(),abs(p2[-3:]).max()/abs(p2).max()
        return D,l4
if __name__=='__main__':
    import time
    for g,nx,K in ((1.,41,60),(.1,61,400),(.1,81,250),(.05,81,500)):
        t=time.time(); S=Sol(Pot([(1.,0.)]),g,nx,K); D,l=S.run(True); print(g,nx,K,'gD %.9f g3l4 %.9f via phi3 %.9f k3 %.1e tail %.1e %.1e  %.1fs'%(g*D,g**3*l,g**3*S.l4b,S.odd3,*S.tail,time.time()-t),flush=True)
