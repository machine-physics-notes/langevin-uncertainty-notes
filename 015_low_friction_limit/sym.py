# full dynamics: Theta(kappa) = Theta(-kappa - F), direct eigenvalues of -T + kappa v (V = cos x + 0.4 sin 2x would also do; here two potentials)
import sys, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigs
sys.argv = ['x', '0.3', '0.7', '14', '50']; src = open('full.py').read().split("Lg = ")[0]; exec(src)
c = {1: (0.5, 0), 2: (0.0, 0.4)}                                  # V = cos x + 0.8 sin 2x (lopsided): V' multiplication matrix in Fourier space
Vp = sum(sp.diags([np.full(M - j, 1j * j * (A - 1j * B) / 1), np.full(M - j, -1j * j * (A + 1j * B) / 1)], [-j, j]) for j, (A, B) in c.items())
Lg = (sp.kron(dx, vmat) - sp.kron(Vp, a)) / g - sp.kron(Ix, num) + F * sp.kron(Ix, a)
for kap in (0.15, 0.4):
    r = [eigs((Lg + q * sp.kron(Ix, vmat)).tocsc(), k=1, sigma=0.3 + q * (q + F))[0][0] for q in (kap, -kap - F, -kap)]
    print(f'kappa={kap}: Theta(kappa)={r[0]:.8f}  Theta(-kappa-F)={r[1]:.8f}   control Theta(-kappa)={r[2]:.8f}')
