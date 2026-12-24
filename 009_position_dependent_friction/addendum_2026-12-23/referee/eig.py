# slowest eigenvalues of the generator (full matrix, sparse shift-invert)
from spec import *
import scipy.sparse as sp, scipy.sparse.linalg as sl
def slow(dV,Gam,f,u,M,N,k=8):
    x=2*np.pi*np.arange(M)/M;d=sp.csr_matrix(dmat(M));G=sp.diags(Gam(x));F=sp.diags(f-dV(x))
    s=np.sqrt(np.arange(1,N))
    L=sp.kron(sp.eye(N),u*d)+sp.kron(sp.diags(s,-1),d)+sp.kron(sp.diags(s,1),d+F-u*G)-sp.kron(sp.diags(np.arange(N)*1.),G)
    w=sl.eigs(L.tocsc(),k=k,sigma=1e-3,return_eigenvectors=False)
    return w[np.argsort(-w.real)]
V1=cosV(5.42893,.61144)
for n,c in (('K1',.80945),('K4',-.80945)):
    for u,M,N in ((3.,41,80),(3.,51,110)):
        print(n,u,M,N,np.round(slow(V1,vm(1.27357,3.03792,c),4.87826,u,M,N),5),flush=True)
print('K2',np.round(slow(cosV(2.09063,.41275),vm(.75589,2.85666,.89376),2.33784,2.,41,80),5))
