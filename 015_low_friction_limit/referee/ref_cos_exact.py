# claim 5: cos x with elliptic integrals in the distance to the separatrix (no cancellation), P3 elements
import numpy as np, scipy.sparse as sp
from scipy.special import ellipkm1, ellipe, ellipk
import ref_reduced as R
L=2*np.pi
def run_(d):                       # E=1+d
    m1=d/(2+d); r=np.sqrt(2*(2+d)); return 4*r*ellipe(1-m1), 4*ellipkm1(m1)/r
def trap(d):                       # E=1-d, both directions together
    m1=d/2; m=1-m1; K=ellipkm1(m1); return 16*(ellipe(m)-m1*K), 4*K
xg,wg=np.polynomial.legendre.leggauss(8)
nd=np.array([0,.5-np.sqrt(5)/10,.5+np.sqrt(5)/10,1]); C=np.linalg.inv(np.vander(nd,4,increasing=True))
def asm(ne,top,gr):
    I=[];J=[];V=[[],[],[],[]]; nn=1
    for sg in (1,-1,0):
        if sg: mesh=np.unique(np.r_[0,np.exp(np.linspace(np.log(gr),0,ne)),np.linspace(1,top,ne+1)[1:]])
        else: u=np.exp(np.linspace(np.log(gr),0,ne)); mesh=np.unique(np.r_[0,u,2-np.linspace(0,1,ne//2)])
        nel=len(mesh)-1
        for e in range(nel):
            a,b=mesh[e],mesh[e+1];hh=b-a
            k=[0 if e==0 else nn+3*e-1, nn+3*e,nn+3*e+1,nn+3*e+2]
            M_=[np.zeros((4,4)) for _ in range(4)]
            for x,w in zip(xg,wg):
                r=(x+1)/2; dd=a+hh*r; S,T=(run_ if sg else trap)(dd)
                N=np.array([1,r,r*r,r**3])@C; dN=np.array([0,1,2*r,3*r*r])@C/hh
                W=w*hh/2*np.exp(-dd if sg else dd)
                M_[0]+=W*S*np.outer(dN,dN);M_[1]+=W*T*np.outer(N,N);M_[2]+=W*L*sg*np.outer(N,dN);M_[3]+=W*L*sg*np.outer(N,N)
            for i in range(4):
                for j in range(4):
                    I.append(k[i]);J.append(k[j]); [V[q].append(M_[q][i,j]) for q in range(4)]
        nn+=3*nel
    return [sp.csc_matrix((v,(I,J)),shape=(nn,nn)) for v in V]
for ne,top,gr in ((20,28,1e-7),(40,28,1e-7),(40,34,1e-9),(60,34,1e-8)):
    m=asm(ne,top,gr)
    for F in (0.,.1,.5,1.,-1.):
        s=R.series(m,F); print(ne,top,gr,'F',F,*['%.8f'%x for x in s],*(['b %.6f T3/F %.6f'%((F*s[1]-s[0])/F**3,s[2]/F)] if F else []),flush=True)
