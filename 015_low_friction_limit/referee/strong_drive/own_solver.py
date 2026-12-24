"""Referee's own solver, written without looking at or importing the author's code path (different variable: u = v - F, not z = v - F + g C).
Full dynamics:  dx = v dt,  dv = (-V'(x) + g F - g c(x) v) dt + sqrt(2 g c(x)) dW,  ring of length 2 pi.
With v = F + u:  G = (F + u) d_x + (-V' - g F (c-1) - g c u) d_u + g c d_u^2.
Basis: exp(ikx) times normalised Hermite polynomials in s = u - s0 (Gaussian reference weight in s, uniform in x).  Reference mean s0 can be moved: a second resolution test.
Outputs <v>, D (Green-Kubo form, D = -<(v-<v>) psi>, G psi = v - <v>) and a second D from the noise-gradient form (martingale: Y - <v>t = -psi + int psi_u dW-type term),
2 D = <2 g c psi_u^2>.
"""
import sys
import numpy as np
from scipy.linalg import lu_factor, lu_solve

M = 512
X = np.arange(M) * 2 * np.pi / M


def coef(f):
    return np.fft.fft(f) / M


def primitive(f):
    """zero-mean primitive of the zero-mean part of f"""
    a = np.fft.fft(f)
    q = np.fft.fftfreq(M, 1 / M)
    b = np.zeros_like(a)
    b[q != 0] = a[q != 0] / (1j * q[q != 0])
    b[M // 2] = 0
    return np.fft.ifft(b).real


def deriv(f):
    a = np.fft.fft(f)
    q = np.fft.fftfreq(M, 1 / M)
    a = a * 1j * q
    a[M // 2] = 0
    return np.fft.ifft(a).real


def toep(f, K):
    a = coef(f)
    k = np.arange(-K, K + 1)
    return a[(k[:, None] - k[None, :]) % M]


def run(V, c, g, F, K=16, N=40, s0=0.0):
    k = np.arange(-K, K + 1)
    nx = 2 * K + 1
    n = np.arange(N)
    up = np.diag(np.sqrt(n[1:]), -1)      # raising
    dn = np.diag(np.sqrt(n[1:]), 1)       # d/ds
    S = up + dn                           # multiplication by s
    I = np.eye(N)
    U = S + s0 * I                        # multiplication by u
    dx = np.diag(1j * k)
    Mc = toep(c, K)
    Mf = toep(-deriv(V) - g * F * (c - 1), K)
    G = np.kron(dx, F * I + U) + np.kron(Mf, dn) + g * np.kron(Mc, dn @ dn - U @ dn)
    m = nx * N
    e0 = np.zeros(m, complex)
    e0[K * N] = 1.0                        # the constant function
    # stationary law: row vector p with p G = 0, p e0 = 1
    B = G + np.outer(e0, e0.conj())
    lu = lu_factor(B, check_finite=False)
    p = lu_solve(lu, e0.conj(), trans=1, check_finite=False)   # p B = e0^H  (p e0 = 1 and p G = 0)
    p = p / (p @ e0)
    vel = np.kron(np.eye(nx), F * I + U)
    v1 = vel @ e0
    vm = (p @ v1).real
    rhs = v1 - vm * e0
    psi = lu_solve(lu, rhs, check_finite=False)
    psi = psi - (p @ psi) * e0
    D = -(p @ (vel @ psi - vm * psi)).real
    # second form: evaluate psi_s on a grid with Gauss-Hermite nodes, weight with the density
    y, w = np.polynomial.hermite_e.hermegauss(N + 10)
    w = w / w.sum()
    H = np.empty((N, len(y)))
    H[0] = 1
    H[1] = y
    for j in range(2, N):
        H[j] = (y * H[j - 1] - np.sqrt(j - 1) * H[j - 2]) / np.sqrt(j)
    E = np.exp(1j * np.outer(X, k))
    gr = lambda a: ((E @ a.reshape(nx, N)) @ H)
    dens = (np.exp(-1j * np.outer(X, k)) @ p.reshape(nx, N) @ H).real      # density relative to the reference measure (p pairs without conjugation)
    psis = gr(np.kron(np.eye(nx), dn) @ psi).real
    D2 = g * (dens * c[:, None] * psis ** 2 * w[None]).sum() / M
    res = abs(p @ G).max()
    tail = max(abs(p.reshape(nx, N)[:, -3:]).max(), abs(psi.reshape(nx, N)[:, -3:]).max() / abs(psi).max())
    return vm, D, D2, res, tail


def constants(V, c, g):
    C = primitive(c - 1)
    V = V - V.mean()
    av = lambda f: float(f.mean())
    return dict(cV=av(c * V), C2=av(C * C), V2=av(V * V), VC=av(V * C), C2Vp=av(C * C * deriv(V)), C=C)


if __name__ == '__main__':
    pass
