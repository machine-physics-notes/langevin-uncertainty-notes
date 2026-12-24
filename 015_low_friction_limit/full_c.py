# full dynamics with friction g c(x): V = cos x + 0.4 sin 2x, c = 1 + 0.6 cos x + 0.3 sin 2x (Cov(c,V) = 0.3 + 0.06 = 0.36). Hermite basis centred at speed u.
# usage: full_c.py g F Nx Nv u sign   (sign = -1 flips c -> 1 - ..., the control with negative covariance)
import sys, time, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
g, F = float(sys.argv[1]), float(sys.argv[2]); Nx, Nv = int(sys.argv[3]), int(sys.argv[4]); u = float(sys.argv[5]); sg = float(sys.argv[6]); t0 = time.time()
M = 2 * Nx + 1; k = np.arange(-Nx, Nx + 1); Ix = sp.identity(M); Iv = sp.identity(Nv); rt = np.sqrt(np.arange(1, Nv)); a = sp.diags(rt, 1); w = a + a.T
vm = w + u * Iv                                                   # v = u + w, Gaussian weight in w; d_v = a
def mult(ab):                                                     # multiplication by sum A cos jx + B sin jx
    return sum(sp.diags([np.full(M - j, (A - 1j * B) / 2), np.full(M - j, (A + 1j * B) / 2)], [-j, j]) for j, (A, B) in ab.items())
Vp = mult({1: (0, -1.0), 2: (0.8, 0)}); c = Ix + sg * mult({1: (0.6, 0), 2: (0, 0.3)}); dx = sp.diags(1j * k)
L = (sp.kron(dx, vm) - sp.kron(Vp, a)) / g + F * sp.kron(Ix, a) + sp.kron(c, a @ a - vm @ a)
T = (-L).tocsc(); N = M * Nv; i0 = Nx * Nv; one = np.zeros(N, complex); one[i0] = 1
lu = splu((T + sp.csc_matrix(([1.0], ([i0], [i0])), shape=(N, N))).tocsc()); y = lu.solve(one, trans='H'); h = y / np.conj(np.vdot(y, one)); v = sp.kron(Ix, vm).tocsr()
r = v @ one; t1 = np.vdot(h, r); f = lu.solve(r - t1 * one); f = f - np.vdot(h, f) * one; t2 = np.vdot(h, v @ f)
tail = np.abs(f.reshape(M, Nv)[:, -3:]).max() / np.abs(f).max(); th = np.abs(h.reshape(M, Nv)[:, -3:]).max() / np.abs(h).max()
print(f'sign={sg:+.0f} g={g} F={F} Nx={Nx} Nv={Nv} u={u}  <v>/F={t1.real/F:.7f}  Q/2={F*t2.real/t1.real:.7f}  1-4a/F^2={1-4*sg*0.36/F**2:.5f}  tails {tail:.0e} {th:.0e} {time.time()-t0:.0f}s', flush=True)
