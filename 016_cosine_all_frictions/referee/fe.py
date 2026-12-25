"""Independent solver (referee): spectral finite elements in v (graded, order p, weight exp(-v^2/2)), Fourier in x on u = f exp(-V/2). V = a cos x."""
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.special import iv
from numpy.polynomial.legendre import leggauss
class FE:
    def __init__(s, g, M=24, ne=60, p=5, vmax=8.5, a=1.0):
        s.g, s.M, s.a = g, M, a; h = min(0.12, .35*np.sqrt(g))
        t = np.linspace(0, 1, ne//2 + 1); s.edges = e = None
        # uniform-ish fine mesh on |v|<2.4, coarser outside, symmetric, node at 0
        nin = int(np.ceil(2.4/h/2)); inn = np.linspace(0, 2.4, nin + 1); out = np.linspace(2.4, vmax, 22)[1:]
        pos = np.concatenate([inn, out]); e = np.concatenate([-pos[::-1], pos[1:]]); s.edges = e
        # Gauss-Lobatto-like (Chebyshev) nodes
        xi = -np.cos(np.pi*np.arange(p + 1)/p); q, w = leggauss(p + 6)
        Lm = np.array([[np.prod([(y - xi[k])/(xi[j] - xi[k]) for k in range(p + 1) if k != j]) for j in range(p + 1)] for y in q])
        dL = np.array([[sum(1/(xi[j] - xi[m])*np.prod([(y - xi[k])/(xi[j] - xi[k]) for k in range(p + 1) if k not in (j, m)]) for m in range(p + 1) if m != j) for j in range(p + 1)] for y in q])
        n = p*(len(e) - 1) + 1; s.n = n; mats = {k: [] for k in 'MVDK'}; I, Jc = [], []; s.vn = np.zeros(n); s.Q = []
        QV, QW, QI, QL, QD = [], [], [], [], []
        for c in range(len(e) - 1):
            hh = (e[c + 1] - e[c])/2; mid = (e[c + 1] + e[c])/2; v = mid + hh*q; ww = w*hh*np.exp(-v*v/2)/np.sqrt(2*np.pi); d = dL/hh; id = p*c + np.arange(p + 1); s.vn[id] = mid + hh*xi
            i, j = np.meshgrid(id, id, indexing='ij'); I.append(i.ravel()); Jc.append(j.ravel())
            mats['M'].append((Lm.T*ww@Lm).ravel()); mats['V'].append((Lm.T*(ww*v)@Lm).ravel()); mats['D'].append((Lm.T*ww@d).ravel()); mats['K'].append((d.T*ww@d).ravel())
            QV.append(v); QW.append(ww); r = np.repeat(np.arange(len(q)), p + 1) + c*len(q); QI.append((r, np.tile(id, len(q)))); QL.append(Lm.ravel()); QD.append(d.ravel())
        I, Jc = np.concatenate(I), np.concatenate(Jc); s.m = {k: sp.csr_matrix((np.concatenate(x), (I, Jc)), (n, n)) for k, x in mats.items()}
        s.qv, s.qw = np.concatenate(QV), np.concatenate(QW); r = np.concatenate([a_[0] for a_ in QI]); cc = np.concatenate([a_[1] for a_ in QI])
        s.B0 = sp.csr_matrix((np.concatenate(QL), (r, cc)), (len(s.qv), n)); s.B1 = sp.csr_matrix((np.concatenate(QD), (r, cc)), (len(s.qv), n))
        k = np.arange(-M, M + 1); s.k = k; nx = len(k); Dx = sp.diags(1j*k); S = sp.diags([np.full(nx - 1, 1/(2j)), np.full(nx - 1, -1/(2j))], [-1, 1])*a   # a sin x
        Ix = sp.eye(nx); m = s.m
        s.B = (g*sp.kron(m['K'], Ix) - sp.kron(m['V'], Dx) - sp.kron(m['D'] - .5*m['V'], S)).tocsc()
        s.Mm = sp.kron(m['M'], Ix).tocsr(); s.Vm = sp.kron(m['V'], Ix).tocsr()
        om = iv(np.abs(k), a/2)*(-1.0)**(k % 2)/np.sqrt(iv(0, a)); s.om = np.kron(np.ones(n), om).astype(complex); s.v1 = np.kron(s.vn, om).astype(complex); s.R = n
        # pin: add rank-one through a bordered system
        mo = s.Mm@s.om; mo[np.abs(mo) < 1e-14] = 0
        BB = sp.bmat([[s.B, sp.csc_matrix(mo[:, None])], [sp.csc_matrix(mo.conj()[None]), None]]).tocsc(); s.lu = splu(BB); s.mo = s.Mm@s.om
    def solve(s, rhs): return s.lu.solve(np.append(rhs, 0))[:-1]
    def ip(s, f, h): return np.vdot(f, s.Mm@h).real
    def ref(s, f): return f.reshape(s.n, -1)[::-1].ravel()
    def run(s):
        s.p1 = s.solve(s.Mm@s.v1); D = s.ip(s.v1, s.p1); r2 = s.Vm@s.p1 - D*s.mo; s.p2 = s.solve(r2); r3 = s.Vm@s.p2 - D*(s.Mm@s.p1); p3 = s.solve(r3)
        l4a = s.ip(s.v1, p3); l4b = np.vdot(s.ref(s.p2), s.Vm@s.p1).real + D*s.ip(s.ref(s.p1), s.p1); s.D, s.l4 = D, l4a; return D, l4a, l4b
    def dvn(s, f): f = f.reshape(s.n, -1); return np.vdot(f, s.m['K']@f).real
if __name__ == '__main__':
    import sys, time
    for g in map(float, sys.argv[1:]):
        for (M, p) in ((16, 5), (24, 6)):
            t = time.time(); F = FE(g, M=M, p=p); D, a, b = F.run(); e = (F.p1 + F.ref(F.p1))/2
            print(f'g {g:g} M{M} p{p} n{F.n} gD {g*D:.9f} g3l4 {g**3*a:.9f} (alt {g**3*b:.9f}) g*l4 {g*a:.7f} l4/D {a/D:.6f}  2g|dv e1|^2 {2*g*F.dvn(e):.8f} {time.time()-t:.1f}s', flush=True)
