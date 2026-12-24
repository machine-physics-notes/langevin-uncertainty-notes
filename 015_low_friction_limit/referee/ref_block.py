# block elimination in the Hermite index (full dynamics), friction g c(x); convergence in K and N shown
import numpy as np, sys
from ref_full import Vh
CC={'1':{}, 'c1':{1:.25,-1:.25,2:.175*np.exp(.5j),-2:.175*np.exp(-.5j)}}   # c1 = 1 + .5 cos x + .35 cos(2x+.5)
def conv(d,n,z=0.):
    M=np.zeros((n,n),complex)
    for q,c in d.items(): M+=np.diag(c*np.ones(n-abs(q)),-q)
    return M+z*np.eye(n)
# Hermite functions about the velocity m0 (weight of a Maxwellian moved by m0): needed at large F
def run(name,cn,g,F,K,N,m0=0.,nmax=4):
    ks=np.arange(-K,K+1); n=len(ks); C=np.diag(1j*ks+g*F)-conv({q:1j*q*c for q,c in Vh[name].items()},n); W=conv(CC[cn],n,1.); C=C-g*m0*W; D0=np.diag(1j*m0*ks)
    dx=1j*ks; Mi=np.empty((N,n,n),complex); Mi[N-1]=np.linalg.inv(D0-g*(N-1)*W)
    for m in range(N-2,-1,-1):
        M=-(m+1)*(C@Mi[m+1])*dx[None,:]+D0-g*m*W
        if m: Mi[m]=np.linalg.inv(M)
    e=np.zeros(n,complex); e[K]=1
    Mb=np.block([[M,e[:,None]],[e[None,:],np.zeros((1,1))]])
    def solve(r):
        r=r.copy()
        for m in range(N-2,-1,-1): r[m]-=np.sqrt(m+1)*(C@(Mi[m+1]@r[m+1]))
        u=np.empty_like(r); u[0]=np.linalg.solve(Mb,np.r_[r[0],0])[:n]
        for m in range(1,N): u[m]=Mi[m]@(r[m]-np.sqrt(m)*dx*u[m-1])
        return u
    rho=np.empty((N,n),complex); rho[0]=np.linalg.solve(Mb.T,np.r_[np.zeros(n),1])[:n]
    for m in range(1,N): rho[m]=-np.sqrt(m)*((rho[m-1]@C)@Mi[m])
    one=np.zeros((N,n),complex); one[0,K]=1; rho/=np.sum(rho*one); s=np.sqrt(np.arange(1,N))[:,None]
    def v(f): o=m0*f; o[:-1]+=s*f[1:]; o[1:]+=s*f[:-1]; return o
    fs=[one];Th=[0]
    for k in range(1,nmax+1):
        w=v(fs[-1]); Th.append(np.sum(rho*w)); u=solve(g*(-w+sum(Th[j]*fs[k-j] for j in range(1,k+1))))
        fs.append(u-np.sum(rho*u)*one)
    f=fs[1]; tail=max(np.linalg.norm(z[-10:])/np.linalg.norm(z) for z in (rho,f)); xt=max(np.linalg.norm(z[:,[0,1,-2,-1]])/np.linalg.norm(z) for z in (rho,f))
    return np.real(Th[1:]),tail,xt
if __name__=='__main__':
    name,cn=sys.argv[1:3]
    for a in sys.argv[3:]:
        g,F,K,N,m0=a.split(','); T,t1,t2=run(name,cn,float(g),float(F),int(K),int(N),float(m0))
        print(name,cn,'g,F,K,N',a,*['%.7f'%x for x in T],'Q/2 %.7f'%(float(F)*T[1]/T[0]) if float(F) else '','tail v %.0e x %.0e'%(t1,t2),flush=True)

