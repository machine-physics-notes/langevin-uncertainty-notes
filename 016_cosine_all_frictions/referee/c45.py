"""C4 for an asymmetric periodic V, C5 scan; own Hermite x Fourier solver."""
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
def solve(g, Vh, M, K):       # Vh: dict k -> Fourier coefficient of V (k>0), real V
    k = np.arange(-M, M + 1); nx = len(k); n = np.arange(K); Dx = sp.diags(1j*k).tocsr(); Vp = sp.csr_matrix((nx, nx), dtype=complex)
    for j, c in Vh.items():
        for s, cc in ((j, c), (-j, np.conj(c))): Vp = Vp + sp.diags([np.full(nx - abs(s), 1j*s*cc)], [-s])
    up = sp.diags([np.sqrt(n[1:])], [-1]); dn = sp.diags([np.sqrt(n[1:])], [1]); I = sp.eye(nx)
    B = (g*sp.kron(sp.diags(n*1.), I) - sp.kron(up, Dx + Vp/2) - sp.kron(dn, Dx - Vp/2)).tocsc()
    x = 2*np.pi*np.arange(512)/512; V = sum(2*np.real(c*np.exp(1j*j*x)) for j, c in Vh.items()); o = np.fft.fft(np.exp(-V/2))/512; o = o[k % 512]; o = o/np.linalg.norm(o)
    om = np.zeros(K*nx, complex); om[:nx] = o; v1 = np.zeros(K*nx, complex); v1[nx:2*nx] = o
    lu = splu(sp.bmat([[B, sp.csc_matrix(om[:, None])], [sp.csc_matrix(om.conj()[None]), None]]).tocsc()); S = lambda r: lu.solve(np.append(r, 0))[:-1]
    vm = sp.kron(up + dn, I); p1 = S(v1); D = np.vdot(v1, p1).real; p2 = S(vm@p1 - D*om); p3 = S(vm@p2 - D*p1); l4 = np.vdot(v1, p3).real
    P = p1.reshape(K, nx); ev = (n[::2, None]*abs(P[::2])**2).sum(); return D, l4, 2*g*ev
asym = {1: .5 + .2j, 2: .3 - .35j, 3: .1j}
for g in (.3, 1., 4.):
    h = 1e-3*g; f = lambda s: s*solve(s, asym, 20, 110)[0]; print('C4 asym V g', g, 'finite diff d(gD)/dg', (f(g + h) - f(g - h))/(2*h), ' 2g|dv e1|^2', solve(g, asym, 20, 110)[2])
c = {1: .5}; prev = None; bad = 0
for g in np.geomspace(.04, 300, 90):
    D, l, _ = solve(g, c, 14 if g > .2 else 24, int(min(500, 40 + 22/g))); a = (g**3*l, l/D)
    if prev: bad += a[0] < prev[0]; up_ = a[1] > prev[1]
    if prev and up_: print('l4/D increases at', g)
    prev = a
    if abs(np.log10(g)*4 % 1) < .1: print(f'g {g:.4g} g3l4 {a[0]:.6g} l4/D {a[1]:.6g}')
print('violations of g3l4 monotone:', bad)
from scipy.linalg import eigh_tridiagonal
for n in (4000, 16000, 64000, 256000):
    xx = np.linspace(0, np.pi, n + 1); mid = (xx[1:] + xx[:-1])/2; hh = xx[1]; m = np.exp(-np.cos(mid)); k = m/np.sin(mid)**2/hh; mass = np.exp(-np.cos(xx[1:-1]))*hh
    print('lemma eig', n, eigh_tridiagonal((k[1:] + k[:-1])/mass, -k[1:-1]/np.sqrt(mass[1:]*mass[:-1]), select='i', select_range=(0, 0))[0])
