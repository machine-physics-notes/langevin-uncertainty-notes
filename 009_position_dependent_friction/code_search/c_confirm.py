"""strong-drive TUR violation with gam(x): convergence table (solver2), method 1b = block LU in real space (fresh code), controls"""
import sys,json; sys.path.insert(0,r'.')
from solver2 import driven2
import numpy as np
from scipy.linalg import lu_factor,lu_solve
def driven1(Vf,gf,f,Nx,N):
    """real-space collocation, symmetrised Hermite centred at v=0, block LU. gf = full friction g*gam(x)"""
    x=2*np.pi*np.arange(Nx)/Nx; V=Vf(x); V=V-V.min(); gam=gf(x)
    j=np.arange(Nx); d=j[:,None]-j[None,:]
    with np.errstate(all='ignore'): Dm=.5*(-1.)**d/np.sin(np.pi*d/Nx)
    Dm[j,j]=0; s=np.exp(-V/2); A=s[:,None]*Dm/s[None]; s/=np.linalg.norm(s); U=A.T-f*np.eye(Nx)
    # -L blocks: (n,n-1): -sqrt(n)A ; (n,n+1): sqrt(n+1)U ; diag n gam.  Schur S_{n-1}=(n-1)gam + n U S_n^-1 A
    F=[None]*(N+1); S=np.diag(N*gam)
    for n in range(N,0,-1):
        F[n]=lu_factor(S); S=np.diag((n-1)*gam)+n*U@lu_solve(F[n],A)
    # left null: pi_0 S_0=0 ; pi_n = pi_{n-1} * (-sqrt(n)U) S_n^-1
    uu,ss,vt=np.linalg.svd(S); p0=uu[:,-1]; pi=np.zeros((N+1,Nx)); pi[0]=p0/(p0@s)
    for n in range(1,N+1): pi[n]=-np.sqrt(n)*lu_solve(F[n],U.T@pi[n-1],trans=1)
    F[0]=lu_factor(S+np.outer(s,s)*0+np.outer(p0,s))       # bordered
    J=pi[1]@s
    b=np.zeros((N+1,Nx)); b[1]=s; b[0]=-J*s
    c=[None]*(N+1); c[N]=b[N]
    for n in range(N,0,-1): c[n-1]=b[n-1]-np.sqrt(n)*U@lu_solve(F[n],c[n])
    y=np.zeros_like(b); y[0]=lu_solve(F[0],c[0])
    for n in range(1,N+1): y[n]=lu_solve(F[n],c[n]+np.sqrt(n)*A@y[n-1])
    y[0]-=(pi*y).sum()*s
    sq=np.sqrt(np.arange(1,N+1))[:,None]; vy=np.zeros_like(y); vy[1:]+=sq*y[:-1]; vy[:-1]+=sq*y[1:]
    return J,(pi*vy).sum()
if __name__=='__main__':
    c=np.cos; out=[]
    for U,g,F,al in ((1.,.4,4.,.9),(1.,.4,4.,0.),(1.,.2,5.,.9),(1.,.8,4.,.9),(.3,.4,4.,.9),(0.,.4,4.,.9)):
        f=g*F; tab=[]
        for M,N in ((8,30),(12,45),(16,70),(24,110)):
            J,D,t=driven2({1:(U,0.)},{0:(g,0.),1:(g*al,0.)},f,M,N,F); tab.append(['solver2',M,N,float(J),float(D),float(f*D/J)])
        for Nx,N in ((33,80),(49,130)):
            J,D=driven1(lambda x:U*c(x),lambda x:g*(1+al*c(x)),f,Nx,N); tab.append(['driven1',Nx,N,float(J),float(D),float(f*D/J)])
        out.append(dict(U=U,g=g,f=f,al=al,table=tab)); print(U,g,f,al); [print('   ',t) for t in tab]
    json.dump(out,open(r'c_confirm.json','w'),indent=1)
