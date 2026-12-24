"""Independent check: matrix perturbation series in the Fourier x Hermite basis (no closed forms used).
L = (a+a^T) d_x + A sin(p x) a - g(1+b cos(n x)) N + k(a+a^T).  (Hermite, weight exp(-v^2/2); similarity by e^{-V/2} not used.)
mode 1: triple power series in (k,A,b) about the free operator. mode 2: series in k only, full A,b (sparse LU)."""
import itertools, sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla


def ops(g, M, H, n=1, p=1):
    m = np.arange(-M, M+1); I = sp.identity(2*M+1)
    a = sp.diags(np.sqrt(np.arange(1, H)), 1); N = sp.diags(np.arange(H, dtype=float)); v = a + a.T
    T = lambda q: sp.diags(np.ones(2*M+1-q), -q)          # e^{iqx}: m -> m+q
    sinp = p*(T(p) - T(p).T)/2j;   # -V' = A p sin(p x); factor p was missing in run 1
    cosn = (T(n) + T(n).T)/2
    L0 = sp.kron(sp.diags(1j*m), v) - g*sp.kron(I, N)
    return L0, sp.kron(I, v), sp.kron(sinp, a), -g*sp.kron(cosn, N)


def solver(L, i0):
    """solve (L-theta0)psi = r with psi[i0]=0, r orth. to left vector (row bordered)."""
    n = L.shape[0]
    e = sp.csc_matrix(([1.0], ([i0], [0])), (n, 1))
    return e


def triple(g, M, H, n, p, kmax, orders):
    L0, K, PA, PB = [x.tocsr() for x in ops(g, M, H, n, p)]
    size = L0.shape[0]; i0 = M*H
    keep = np.r_[0:i0, i0+1:size]
    # L0 has zero row/col structure at i0?  row i0: <0,0|L0 = 0 (m=0: v*0 - g*0). column too.
    lu = sla.splu(L0[keep][:, keep].tocsc())
    psi = {}; th = {}
    psi[(0, 0, 0)] = np.zeros(size, complex); psi[(0, 0, 0)][i0] = 1; th[(0, 0, 0)] = 0
    todo = sorted({(k, i, j) for k in range(kmax+1) for (I, J) in orders for i in range(I+1) for j in range(J+1)},
                  key=sum)
    for t in todo:
        if sum(t) == 0: continue
        r = np.zeros(size, complex)
        for ax, P in enumerate((K, PA, PB)):
            s = list(t); s[ax] -= 1; s = tuple(s)
            if s in psi: r += P @ psi[s]
        th[t] = r[i0]
        for s in itertools.product(*(range(x+1) for x in t)):
            q = tuple(x-y for x, y in zip(t, s))
            if s != t and sum(s) and s in th and q in psi: r -= th[s]*psi[q]
        x = np.zeros(size, complex); x[keep] = lu.solve(-r[keep]); psi[t] = x
    return th


def full(g, A, b, M, H, n=1, p=1):
    L0, K, PA, PB = ops(g, M, H, n, p)
    L = (L0 + A*PA + b*PB).tocsc(); size = L.shape[0]; i0 = M*H
    # right null vector = const (i0). left null vector = exp(-V) => coefficients at Hermite 0
    from scipy.special import iv
    m = np.arange(-M, M+1)
    l = np.zeros(size, complex)
    for q in range(-(M//p), M//p+1): l[(q*p+M)*H] = iv(abs(q), abs(A))*(-np.sign(A) if q % 2 else 1)/iv(0, A) if A else (q == 0)
    e = np.zeros(size, complex); e[i0] = 1
    B = sp.bmat([[L, sp.csc_matrix(e[:, None])], [sp.csc_matrix(l[None, :]), None]]).tocsc()
    lu = sla.splu(B)
    psi = [e]; th = [0]
    for j in range(1, 5):
        r = K @ psi[j-1]; t = l @ r; th.append(t)
        r = r - sum(th[i]*psi[j-i] for i in range(1, j+1))
        psi.append(lu.solve(np.r_[-r, 0])[:-1])
    return th[2].real, th[4].real


if __name__ == "__main__":
    print("convention checks (full):", full(1, 1, 0, 14, 60), full(1, -.43, .9, 30, 90), full(1, -.43, .9, 40, 120))
    for g, H in ((1, 60), (.2, 200), (4, 40), (.5, 100), (.1, 500)):
        t = triple(g, 2, H, 1, 1, 4, [(2, 0), (1, 1), (0, 2)])
        print("g", g, "a,c,d", *(f"{t[(4,)+o].real:.10g}" for o in ((2, 0), (1, 1), (0, 2))),
              "first/zero order", t[(4, 0, 0)], t[(4, 1, 0)], t[(4, 0, 1)], "D: ", *(f"{t[(2,)+o].real:.8g}" for o in ((2, 0), (1, 1), (0, 2))))
    print("W1 odd orders + 4th order, single harmonic")
    for g, H in ((1, 80), (.2, 260), (.1, 600), (4, 50)):
        t = triple(g, 4, H, 1, 1, 4, [(4, 0), (3, 1), (2, 2), (1, 3), (0, 4)])
        print(g, "third", max(abs(t[(4, i, 3-i)]) for i in range(4)), "fourth", [f"{t[(4, 4-i, i)].real:.6g}" for i in range(5)])
    print("W6: V=A cos x, gam=1+b cos 2x, g=1")
    for H in (50, 90):
        t = triple(1, 5, H, 2, 1, 4, [(3, 0), (2, 1), (1, 2), (0, 3)])
        print(H, {k: f"{x.real:.9g}" for k, x in t.items() if k[0] == 4})
    a1, d2 = triple(1, 5, 60, 2, 1, 4, [(2, 0)])[(4, 2, 0)].real, triple(1, 5, 60, 2, 1, 4, [(0, 2)])[(4, 0, 2)].real
    for h in (.04, .02):
        F = lambda A, b: full(1, A, b, 12, 60, 2, 1)[1]
        print("full diff A^2 b at", h, (F(h, h)-F(h, -h))/(2*h**3))
    print("n-th harmonic scaling: n=2,3 at g=1 vs closed")
    from closed import acd
    for n in (2, 3):
        t = triple(1, 2*n, 80, n, n, 4, [(2, 0), (1, 1), (0, 2)])
        print(n, [t[(4,)+o].real for o in ((2, 0), (1, 1), (0, 2))], [x/n**3 for x in acd(1/n)])
    print("direct full solver, weak negative: lam4/b^2 at best ratio")
    for g, M, H in ((1, 8, 60), (.2, 8, 260), (4, 8, 40)):
        a, c, d = acd(g); r = -c/2/a
        for b in (.1, .03, .01): print(g, b, full(g, r*b, b, M, H)[1]/b**2, "pred", d-c*c/4/a)
