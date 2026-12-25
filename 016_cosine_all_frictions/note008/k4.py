"""Equilibrium fourth cumulant of the displacement, underdamped Langevin motion in a 1D periodic potential (period 2 pi, m = T = 1, friction g).
Cumulant generating function of X_t: lambda(k) t, lambda = D k^2 + lam4 k^4 + ...;  kappa4 = 24 lam4.  Weak drive: Q/2 = 1 + f^2 lam4/D + O(f^3).

Route (shares nothing with drive.py / second_order.py of note 007, which switch on a force and difference): fourth-order perturbation theory at ZERO force.
  phi = R v, psi = v phi - D, lam4 = <theta psi, R psi> + D (|even part of phi|^2 - |odd part|^2),  R = (-L)^{-1} on mean-zero functions, theta = velocity reversal.
Basis: Fourier in x times Hermite in v, after the similarity transform u = e^{-V/2} h that makes the streaming part antisymmetric:
  L~ = a^+ (d_x + V'/2) + a (d_x - V'/2) - g a^+ a.
usage: k4.py test
"""
import sys, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu


def shift(n, m):
    return sp.diags(np.ones(n - abs(m)), -m, shape=(n, n))


class K4:
    def __init__(s, M, K):
        s.M, s.K = M, K; s.k = np.arange(-M, M + 1); s.nk = 2 * M + 1; s.N = s.nk * K
        j = np.arange(1, K); s.up = sp.diags(np.sqrt(j), -1, shape=(K, K)).tocsr(); s.dn = s.up.T.tocsr()
        s.par = np.repeat((-1.) ** np.arange(K), s.nk)
        s.vmul = sp.kron(s.up + s.dn, sp.eye(s.nk)).tocsr()

    def dV(s, V):                                        # V = [(a_m, b_m)]: sum a_m cos m x + b_m sin m x ; returns matrix of V'
        Mx = sp.csr_matrix((s.nk, s.nk), dtype=complex)
        for m, (a, b) in enumerate(V, 1):                # V' = -m a sin mx + m b cos mx ; cos mx = (S_m + S_-m)/2, sin mx = (S_m - S_-m)/2i
            c, d = m * b, -m * a
            Mx = Mx + (c / 2 + d / 2j) * shift(s.nk, m) + (c / 2 - d / 2j) * shift(s.nk, -m)
        return Mx

    def ground(s, V):                                    # Fourier coefficients of e^{-V/2}, unit norm
        n = 16 * s.nk; x = 2 * np.pi * np.arange(n) / n; v = np.zeros(n)
        for m, (a, b) in enumerate(V, 1): v += a * np.cos(m * x) + b * np.sin(m * x)
        c = np.fft.fft(np.exp(-v / 2)) / n; w = c[s.k % n]; lost = 1 - (abs(w) ** 2).sum() / (abs(c) ** 2).sum()
        return w / np.linalg.norm(w), lost

    def solve(s, V, g):
        dx = sp.diags(1j * s.k); Vp = s.dV(V); Dm = dx + Vp / 2; Dd = -dx + Vp / 2
        Lt = sp.kron(s.up, Dm) - sp.kron(s.dn, Dd) - g * sp.kron(sp.diags(np.arange(s.K) * 1.), sp.eye(s.nk))
        w, lost = s.ground(V); Om = np.zeros(s.N, complex); Om[:s.nk] = w
        P = sp.lil_matrix((s.N, s.N), dtype=complex); P[:s.nk, :s.nk] = np.outer(w, w.conj())
        lu = splu((-Lt + P.tocsr()).tocsc())
        res0 = np.linalg.norm(Lt @ Om)                   # how well the truncated ground state is stationary
        phi = lu.solve(s.vmul @ Om); phi -= (Om.conj() @ phi) * Om
        D = ((s.vmul @ Om).conj() @ phi).real
        psi = s.vmul @ phi; psi -= (Om.conj() @ psi) * Om
        chi = lu.solve(psi); chi -= (Om.conj() @ chi) * Om
        s.lu, s.Om, s.phi = lu, Om, phi                  # kept for ident.py
        e2 = (abs(phi[s.par > 0]) ** 2).sum(); o2 = (abs(phi[s.par < 0]) ** 2).sum()
        lam4 = ((s.par * psi).conj() @ chi).real + D * (e2 - o2)
        A = np.abs(phi.reshape(s.K, s.nk)); C = np.abs(chi.reshape(s.K, s.nk))
        bad = max(A[-2:].max() / A.max(), A[:, [0, -1]].max() / A.max(), C[-2:].max() / C.max(), C[:, [0, -1]].max() / C.max(), lost, res0)
        return D, lam4, bad


if __name__ == '__main__':
    if sys.argv[1] == 'test':
        for (M, K) in ((8, 24), (12, 40)):
            S = K4(M, K)
            print('grid', M, K, 'free g=.5: D, lam4, unresolved =', S.solve([], .5), ' (exact 2, 0)')
        sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/../note007_not_included')
        from second_order import Ring, c12
        V = [(1., .4), (-1.2, .9)]
        for g in (.5, 1.5):
            for (M, K) in ((14, 40), (20, 60)):
                D, l4, bad = K4(M, K).solve(V, g); R = Ring(M, K)
                c = [c12(R, V, [], f, g) for f in (.02 * g, .01 * g)]
                print('g', g, 'grid', M, K, 'this file: D %.8f lam4/D %.8f unresolved %.1e' % (D, l4 / D, bad),
                      '| driven route (note 007): D %.8f c2 %.8f ; %.8f' % (c[0][3], c[0][1], c[1][1]))
        for eps in (.1, .05):                            # weak cosine: note 007 has lam4/D -> 4.845 eps^2 at g = 1 (times (1/g)^2 from f/g)
            D, l4, bad = K4(10, 40).solve([(eps, 0.)], 1.); print('eps', eps, 'g 1: lam4/D/eps^2 = %.5f' % (l4 / D / eps ** 2), '(note 007 closed form: 4.845)')
