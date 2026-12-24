"""Referee's own numerical solver (not copied).  Forward operator in the plain variable u = v - F (no shift by g C), Fourier in x times He_n(u)/sqrt(n!), sparse LU.
friction gamma(x) = g c(x), force gF.   p = Gaussian(u) q,   L+ q = -(F + a + A) q_x - (V' + (gamma - g) F) A q - gamma A a q.
L+ q0 = 0, <1,q0> = 1;   v1 = <1, v q0>;   L+ q1 = (v1 - v) q0, <1,q1> = 0;   D = <1, v q1>.      returns <v>, g D, Q/2 = g D F / <v>
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl

M = 512
X = np.arange(M) * 2 * np.pi / M


def toep(f, K):
    a = np.fft.fft(f) / M
    d = {}
    diags, offs = [], []
    n = 2 * K + 1
    for l in range(-2 * K, 2 * K + 1):
        val = a[l % M]
        if abs(val) > 1e-17:
            diags.append(np.full(n - abs(l), val)); offs.append(-l)
    if not diags: return sp.csr_matrix((n, n), dtype=complex)
    return sp.diags(diags, offs, shape=(n, n), format='csr', dtype=complex)


def solve(dV, c, g, F, K, N, shift=0.0):
    """dV, c arrays on the grid X"""
    n = np.arange(N)
    a = sp.diags([np.sqrt(n[1:])], [1], format='csr')            # lowers
    A = a.T.tocsr()                                             # raises
    k = np.arange(-K, K + 1)
    d = sp.diags([1j * k], [0], format='csr')
    In, Ix = sp.identity(N, format='csr'), sp.identity(2 * K + 1, format='csr')
    gam = g * c
    Lp = -(sp.kron(d, F * In + a + A)) - sp.kron(toep(dV + (gam - g) * F, K), A) - sp.kron(toep(gam, K), A @ a)
    size = (2 * K + 1) * N
    i0 = K * N                                                 # component k = 0, n = 0
    # the row i0 of L+ is zero (probability is conserved); replace it by the normalisation <1,q> = given
    Lp = Lp.tolil(); assert abs(Lp[i0]).sum() < 1e-12
    Lp[i0, i0] = 1.0
    lu = sl.splu(Lp.tocsc())
    b = np.zeros(size, complex); b[i0] = 1
    q0 = lu.solve(b)
    v = sp.kron(Ix, F * In + a + A).tocsr()
    q0 += lu.solve(b - Lp.tocsr() @ q0)
    w = v @ q0
    v1 = w[i0].real
    r = v1 * q0 - w; r[i0] = 0
    q1 = lu.solve(r); q1 += lu.solve(r - Lp.tocsr() @ q1)
    D = (v @ q1)[i0].real
    return v1, g * D, g * D * F / v1


if __name__ == '__main__':
    x = X
    # a potential that is not in the text: all of cos x, sin 2x, cos 3x with other weights, and a non-polynomial one
    pots = {'P1: 0.7 sin x - 0.5 cos 2x + 0.3 sin 3x': (0.7 * np.sin(x) - 0.5 * np.cos(2 * x) + 0.3 * np.sin(3 * x), 0.7 * np.cos(x) + 1.0 * np.sin(2 * x) + 0.9 * np.cos(3 * x)),
            'P2: exp(sin x) + 0.4 cos(2x+1)': (np.exp(np.sin(x)) + 0.4 * np.cos(2 * x + 1), np.cos(x) * np.exp(np.sin(x)) - 0.8 * np.sin(2 * x + 1))}
    for name, (V, dV) in pots.items():
        V = V - V.mean(); m = (V * V).mean()
        print(name, ' <V^2> =', round(m, 6))
        for g in (0.4, 1.3, 2.5):
            for a, lab in ((4.0, "g - 4V'/F"), (0.0, 'constant'), (-4.0, "g + 4V'/F")):
                out = []
                for F in (20, 40, 80):
                    c = 1 - a * dV / (g * F)
                    if c.min() <= 0: out.append('   friction not positive   '); continue
                    v, D, q = solve(dV, c, g, F, 16, 16)
                    out.append(f'{(q - 1) * F**4:+9.4f} ({(v / F - 1) * F**4:+.4f}, {(D - 1) * F**4:+.4f})')
                rule = (a * a - 8 * a + 8) * m
                print(f'   g = {g}, {lab:10s}: ' + '  '.join(out) + f'   rule {rule:+.4f} ({-(1 - a) * m:+.4f}, {(a * a - 7 * a + 7) * m:+.4f})')
