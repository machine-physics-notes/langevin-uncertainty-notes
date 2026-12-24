"""Full dynamics for the matched examples of Step 6: V = cos(x)^7, friction g c(x) with c = 1 - t + t V^2/<V^2> (no correlation of friction and potential for any t).
Same method as full_c.py: Fourier modes in x, Hermite functions in v centred at speed u.
usage: python full_sign.py t g F Nx Nv u"""
import sys
import time
from math import comb

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

t, g, F, Nx, Nv, u = (f(x) for f, x in zip((float, float, float, int, int, float), sys.argv[1:]))
t0 = time.time()
M = 2 * Nx + 1
k = np.arange(-Nx, Nx + 1)
Ix, Iv = sp.identity(M), sp.identity(Nv)
a = sp.diags(np.sqrt(np.arange(1, Nv)), 1)
vm = a + a.T + u * Iv                                              # v = u + w, Gaussian weight in w; d_v = a


def cosines(q):
    """Multiplication by the sum of q[j] cos(j x)."""
    return sum(sp.diags([np.full(M - j, A / 2), np.full(M - j, A / 2)], [-j, j]) for j, A in q.items())


def sines(q):
    return sum(sp.diags([np.full(M - j, -0.5j * A), np.full(M - j, 0.5j * A)], [-j, j]) for j, A in q.items())


V = {7 - 2 * i: 2 * comb(7, i) / 2 ** 7 for i in range(4)}          # cos(x)^7
slope = sines({j: -j * A for j, A in V.items()})
c = Ix + cosines({14 - 2 * i: t * 2 * comb(14, i) / comb(14, 7) for i in range(7)})
L = (sp.kron(sp.diags(1j * k), vm) - sp.kron(slope, a)) / g + F * sp.kron(Ix, a) + sp.kron(c, a @ a - vm @ a)
T, N, i0 = (-L).tocsc(), M * Nv, Nx * Nv
one = np.zeros(N, complex)
one[i0] = 1
lu = splu((T + sp.csc_matrix(([1.0], ([i0], [i0])), shape=(N, N))).tocsc())
y = lu.solve(one, trans='H')
h = y / np.conj(np.vdot(y, one))
v = sp.kron(Ix, vm).tocsr()
r = v @ one
t1 = np.vdot(h, r)
f = lu.solve(r - t1 * one)
f = f - np.vdot(h, f) * one
t2 = np.vdot(h, v @ f)
tail = [np.abs(z.reshape(M, Nv)[:, -3:]).max() / np.abs(z).max() for z in (f, h)]
edge = [np.abs(z.reshape(M, Nv)[[0, 1, -2, -1]]).max() / np.abs(z).max() for z in (f, h)]
print(f't={t} g={g} F={F} Nx={Nx} Nv={Nv} u={u}  Q/2 - 1 = {F * t2.real / t1.real - 1:+.4e}   last velocity modes {tail[0]:.0e} {tail[1]:.0e}   last x modes {edge[0]:.0e} {edge[1]:.0e}   {time.time() - t0:.0f} s', flush=True)
