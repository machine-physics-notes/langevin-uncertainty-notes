# 015: Theta_1..4 of the FULL dynamics, V = cos x, Fourier x Hermite basis (observables, weight dx * Gaussian), sparse LU.
# usage: full.py g F Nx Nv
import sys, time, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
g, F = float(sys.argv[1]), float(sys.argv[2]); Nx, Nv = int(sys.argv[3]), int(sys.argv[4]); t0 = time.time()
k = np.arange(-Nx, Nx + 1); M = 2 * Nx + 1; Ix = sp.identity(M); Iv = sp.identity(Nv)
rt = np.sqrt(np.arange(1, Nv)); a = sp.diags(rt, 1); vmat = a + a.T; num = sp.diags(np.arange(Nv).astype(float))   # d_v He_n = sqrt(n) He_{n-1}
dx = sp.diags(1j * k); sinx = sp.diags([np.ones(M - 1) / 2j, -np.ones(M - 1) / 2j], [-1, 1])                          # V' = -sin x
Lg = (sp.kron(dx, vmat) + sp.kron(sinx, a)) / g - sp.kron(Ix, num) + F * sp.kron(Ix, a)
Tm = (-Lg).tocsc(); N = M * Nv; i0 = Nx * Nv; v = sp.kron(Ix, vmat).tocsr()
one = np.zeros(N, complex); one[i0] = 1
# bordered system: [T one; h* 0]; replace by T + one one^H-type rank one: remove kernel by pinning. T one = 0 so column i0 of T is 0; put (row j0) unknown there
# left null vector: y^H T = 0 ; solve with T' = T + one one^T (nonsingular): y^H T' = (y^H one) one^T
Tp = (Tm + sp.csc_matrix(([1.0], ([i0], [i0])), shape=(N, N))).tocsc(); lu = splu(Tp, permc_spec='COLAMD')
y = lu.solve(one, trans='H'); h = y / np.conj(np.vdot(y, one)); dot = lambda f: np.vdot(h, f)
res = np.abs(Tm.conj().T @ h).max()
phi = [one]; Th = [0]
for n in range(1, 5):
    r = v @ phi[-1]; Th.append(dot(r)); r = r - sum(Th[j] * phi[n - j] for j in range(1, n + 1))
    f = lu.solve(r); f = f - dot(f) * one; phi.append(f)
Th = np.real(Th[1:]); tail = max(np.abs(f.reshape(M, Nv)[:, -3:]).max() / np.abs(f).max() for f in phi[1:3])
print(f'g={g} F={F} Nx={Nx} Nv={Nv}  Theta1..4 = ' + '  '.join(f'{t:.7f}' for t in Th) + f'  tail {tail:.1e} res {res:.1e}  {time.time()-t0:.0f}s', flush=True)
