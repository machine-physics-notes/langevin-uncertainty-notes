"""SECOND method, shares nothing with solver1: complex Fourier modes x Hermite in the shifted velocity u=v-c, NOT symmetrised,
sparse LU, finite force. Returns mean velocity and D_f; Q/2 = f D_f/<v>. Potential and friction given as Fourier dicts {m:(a,b)} = a cos mx + b sin mx."""
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
def mult(h,M):
    """matrix of multiplication by h(x)=sum (a cos+b sin) on modes -M..M"""
    n=2*M+1; R=sp.csr_matrix((n,n),dtype=complex)
    for m,(a,b) in h.items():
        if m==0: R=R+a*sp.eye(n)
        else: R=R+sp.diags([np.full(n-m,(a-1j*b)/2)],[-m],shape=(n,n))+sp.diags([np.full(n-m,(a+1j*b)/2)],[m],shape=(n,n))
    return R.tocsr()
def driven2(V,gamma,f,M=16,N=60,c=0.):
    """gamma = full friction coefficient g*gam(x) as dict"""
    n=2*M+1; dV={m:(m*b,-m*a) for m,(a,b) in V.items() if m}
    X=sp.diags(1j*np.arange(-M,M+1)); G=mult(gamma,M); F=f*sp.eye(n)-mult(dV,M)-c*G
    nn=np.arange(N+1.); a=sp.diags([np.sqrt(nn[1:])],[1]); ad=a.T   # a=d/du, u=a+ad on orthonormal Hermite
    I=sp.eye(N+1); num=sp.diags(nn)
    Lg=(sp.kron(c*I+a+ad,X)+sp.kron(a,F)-sp.kron(num,G)).tocsc()
    dim=n*(N+1); one=M                                           # index of the constant function
    vv=sp.kron(c*I+a+ad,sp.eye(n)).tocsr()
    # border the singular matrix with constant function (right null) and left
    e=np.zeros(dim,complex); e[one]=1
    E=sp.csc_matrix(e[:,None])
    K=sp.bmat([[-Lg,E],[E.T,None]],format='csc'); lu=splu(K)
    # left null vector pi: K^T [pi;mu] = [0;1]
    r=np.zeros(dim+1,complex); r[-1]=1
    pi=lu.solve(r,trans='T')[:-1]; pi=pi/pi[one]
    vf=vv@e; J=(pi@vf)
    phi=lu.solve(np.concatenate([vf-J*e,[0]]))[:-1]
    w=vv@phi-J*phi; D=(pi@w)-0*J
    D=D-(pi@phi)*(pi@(vf-J*e))
    P=np.abs(pi.reshape(N+1,n)); H=np.abs(phi.reshape(N+1,n))
    t=max(P[-2:].max()/P.max(),P[:,[0,-1]].max()/P.max(),H[-2:].max()/H.max(),H[:,[0,-1]].max()/H.max())
    return J.real,D.real,t
if __name__=='__main__':
    c1={1:(1.,0.)}
    for g in (1.,.1):
        for ff in (.05,.025): 
            J,D,t=driven2(c1,{0:(g,0)},ff*g,14 if g==1 else 24,40 if g==1 else 160); print('cos g',g,'D',D,'lam4 est (Q/2-1)D/f^2',(ff*g*D/J-1)*D/(ff*g)**2,'tail',t)
    J,D,t=driven2(c1,{0:(.1,0)},.1,24,160);print('g=.1 F=1 Q/2',.1*D/J,'ref 2.34375',t)
    J,D,t=driven2(c1,{0:(.1,0)},.2,24,160,1.);print('g=.1 F=2 Q/2',.2*D/J,'ref 7.1115',t)
    J,D,t=driven2({1:(0.,0.)},{0:(.5,0)},1.,6,30);print('free',J,D,1.*D/J)
