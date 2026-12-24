# Theorem 1 of note 008 (formula for Lam4) against the direct perturbation series, two unequal wells
import numpy as np, ref_reduced as R
V,edges,nn,Es=R.build('lop2'); L=2*np.pi
gx,gw=np.polynomial.legendre.leggauss(8)
def mesh(E0,E1,both):
    l=E1-E0; u=np.exp(np.linspace(np.log(1e-9),0,70))
    return np.unique(np.r_[E0,E0+u*(l/2 if both else 1),(E1-(l/2)*u if both else np.linspace(E0+1,E0+28,60)),E1 if both else E0+28])
def quad(e):
    E0,E1,iv,sg,_,_=e; m=mesh(E0,E1,sg==0); h=np.diff(m); E=(m[:-1,None]+h[:,None]*(gx+1)/2).ravel(); w=(h[:,None]*gw/2).ravel()
    S,T=np.array([R.ints(V,x,iv) for x in E]).T
    if not sg: S,T=2*S,2*T
    return E,w,S,T
def cum(w,f): c=np.cumsum(w*f); return c-w*f/2
E,w,J,T=quad(edges[0]); W=np.exp(-(E-Es))
traps=[(e,quad(e)) for e in edges if e[3]==0]
mass=lambda q:np.sum(q[1]*q[3]*np.exp(-(q[0]-Es)))
Mt=sum(mass(q) for _,q in traps); Z=2*np.sum(w*T*W)+Mt
Lam2=2*L*L/Z*np.sum(w*W/J); p=cum(w,L/J)
g=L*L*W/J-Lam2*T*W; tot=np.sum(w*g); G=tot-cum(w,g)
A=2/Z*np.sum(w*(L/J)*(4*p*G+G*G/(L*W))); B=0
for e,q in traps:
    below=sum(mass(q2) for e2,q2 in traps if e2[1]<=e[0]+1e-9 and e2[2][0][0]>=e[2][0][0]-1e-9 and e2[2][-1][1]<=e[2][-1][1]+1e-9)
    We=np.exp(-(q[0]-Es)); M=below+cum(q[1],q[3]*We); B+=np.sum(q[1]*M*M/We/q[2])
print('trapped edges',[(round(e[0],4),round(e[1],4)) for e,_ in traps]); print('Theorem 1: Lam2 %.7f Lam4 %.7f'%(Lam2,A+Lam2**2/Z*B),' G(0) %.6f Lam2*Mtrap/2 %.6f min G %.2e'%(tot,Lam2*Mt/2,G.min()))
s=R.series(R.assemble('lop2',40),0.); print('direct series Lam2 %.7f Lam4 %.7f'%(s[1],s[3]))
