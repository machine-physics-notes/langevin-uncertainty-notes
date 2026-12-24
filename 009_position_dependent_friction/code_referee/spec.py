"""Own spectral solver. Hermite in w=v-c (N levels) x Fourier (|m|<=K).
Backward: L=(c+a+a^)d_x+(f-V'-g gam c)a - g gam a^a ; tilted L_k=L+k(c+a+a^).
theta(k)=sum theta_j k^j by perturbation on right eigenvector; theta1=<v>,theta2=D,theta4=lam4."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
def ops(N,K,V,G,g,f,c):
    # V,G: dict m->complex Fourier coeff
    M=2*K+1; m=np.arange(-K,K+1)
    dx=sp.diags(1j*m)
    def mul(d):
        A=sp.csr_matrix((M,M),dtype=complex)
        for q,z in d.items(): A=A+z*sp.eye(M,M,k=-q)   # e^{iqx} raises m by q
        return A
    dV=mul({q:1j*q*z for q,z in V.items() if q!=0}); Gm=mul(G); I=sp.eye(M)
    a=sp.diags(np.sqrt(np.arange(1,N)),1,shape=(N,N)); n=sp.diags(np.arange(N)*1.0); In=sp.eye(N)
    vop=sp.kron(c*In+a+a.T,I)
    L=sp.kron(c*In+a+a.T,dx)+sp.kron(a,f*I-dV-g*c*Gm)-g*sp.kron(n,Gm)
    return sp.csc_matrix(L),sp.csc_matrix(vop)
def cum(V,G,g,f,N=60,K=20,c=0.,order=4):
    L,v=ops(N,K,V,G,g,f,c); n=L.shape[0]
    one=np.zeros(n,complex); one[K]=1
    B=sp.bmat([[L,sp.csc_matrix(one[:,None])],[sp.csc_matrix(one[None,:]),None]],format='csc')
    lu=sl.splu(B); r=np.zeros(n+1,complex); r[n]=1
    p=lu.solve(r,trans='T')[:n]          # p^T L = 0, p.1 = 1 (bilinear pairing)
    res=abs(p@L).max()
    us=[one]; th=[0]
    for j in range(1,order+1):
        th.append(p@(v@us[j-1]))
        if j==order: break
        rhs=-(v@us[j-1])
        for i in range(1,j+1): rhs=rhs+th[i]*us[j-i]
        s=lu.solve(np.append(rhs,0)); u=s[:n]; u=u-(p@u)*one; us.append(u)
    th=np.array(th); assert abs(th.imag).max()<1e-6*max(1,abs(th).max()),th
    return th.real,res,p
cos=lambda A,b=0.:{0:b,1:A/2,-1:A/2}
