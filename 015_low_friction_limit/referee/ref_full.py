# referee's own full solver: Fourier in x, normalised Hermite in v
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, sys
Vh={'cos':{1:.5,-1:.5},'lop1':{1:.5,-1:.5,2:-.15j,-2:.15j},'lop2':{1:.5,-1:.5,2:.45*np.exp(.7j),-2:.45*np.exp(-.7j)}}
def mats(name,g,F,Kx,N):
    ks=np.arange(-Kx,Kx+1); n=len(ks); Dx=sp.diags(1j*ks); dV=sp.lil_matrix((n,n),dtype=complex)
    for q,c in Vh[name].items(): dV+=sp.diags([1j*q*c*np.ones(n-abs(q))],[-q],shape=(n,n))
    a=sp.diags([np.sqrt(np.arange(1,N))],[1],shape=(N,N)); ad=a.T; I=sp.identity(n)
    v=sp.kron(a+ad,I,format='csc')
    L=sp.kron(a+ad,Dx)-sp.kron(a,dV)-g*sp.kron(sp.diags(np.arange(N)),I)+g*F*sp.kron(a,I)
    return L.tocsc(),v,n*N,Kx
def series(name,g,F,Kx,N,nmax=4):
    L,v,n,i0=mats(name,g,F,Kx,N); one=np.zeros(n,complex); one[i0]=1
    # L has kernel=one; border with row/col one
    Lb=sp.bmat([[L,sp.csc_matrix(one[:,None])],[sp.csc_matrix(one[None,:]),None]],format='csc'); lu=sl.splu(Lb,permc_spec='NATURAL',diag_pivot_thresh=.1)
    rho=lu.solve(np.r_[np.zeros(n),1.].astype(complex),trans='T')[:n]; rho/=rho@one
    fs=[one];Th=[0]
    for k in range(1,nmax+1):
        th=rho@(v@fs[-1]); Th.append(th)
        rhs=g*(-(v@fs[k-1])+sum(Th[j]*fs[k-j] for j in range(1,k+1)))
        u=lu.solve(np.r_[rhs,0.])[:n]; u-=(rho@u)*one; fs.append(u)
    return np.array(Th[1:]).real, np.abs(np.array(Th[1:]).imag).max()
def principal(name,g,F,k,Kx,N):
    L,v,n,i0=mats(name,g,F,Kx,N); A=(L+g*k*v).tocsc()
    w=sl.eigs(A,k=4,sigma=g*(k*(k+F)+1.5),return_eigenvectors=False); return w[np.argmax(w.real)]/g
if __name__=='__main__':
    name=sys.argv[1]; Kx=int(sys.argv[3]); N=int(sys.argv[4])
    for g in map(float,sys.argv[2].split(',')):
        for F in (.05,.5,1.):
            Th,im=series(name,g,F,Kx,N); print(name,'g',g,'F',F,'K',Kx,'N',N,*['%.6f'%x for x in Th],'FT2/T1 %.6f'%(F*Th[1]/Th[0]),'b %.6f'%((F*Th[1]-Th[0])/F**3),'T3/F %.6f'%(Th[2]/F),'im %.0e'%im,flush=True)
        Th,im=series(name,g,0.,Kx,N); print(name,'g',g,'F 0',*['%.6f'%x for x in Th],flush=True)
        if g>=.05: print('  sym',principal(name,g,1.,.4,Kx,N),principal(name,g,1.,-1.4,Kx,N))
