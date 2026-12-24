# Own solver. p(x,v)=sum c_{n,k} e^{ikx} psi_n((v-u)/s), psi_n = gauss*He_n/sqrt(n!), a+ psi_n=sqrt(n+1)psi_{n+1}
# d/dv=-a+/s, v=u+s(a+a+).  L=-v d/dx-(f-V')d/dv+g gam d/dv(v+d/dv);  V=-A cos x, gam=1+eps cos x
# L p0=0; L p1=-(v-vbar)p0, <1,p1>=0; D=<1,v p1>
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl


def solve(A, g, eps, f, u=None, s=1.0, N=60, K=12):
    F = f / g
    u = F if u is None else u
    nk = 2 * K + 1
    k = np.arange(-K, K + 1)
    ad = sp.diags([np.sqrt(np.arange(1, N))], [-1], shape=(N, N)).tocsr()
    a = ad.T.tocsr()
    In, Ik = sp.identity(N, format='csr'), sp.identity(nk, format='csr')
    dx = sp.diags(1j * k).tocsr()
    up = sp.diags([np.ones(nk - 1)], [-1], shape=(nk, nk)).tocsr()
    dn = up.T.tocsr()
    cos = (up + dn) / 2
    sin = (up - dn) / 2j
    v = u * In + s * (a + ad)
    gam = Ik + eps * cos
    force = f * Ik - A * sin
    fric = -(u / s) * ad - ad @ a - (1 - 1 / s**2) * (ad @ ad)
    L = (-sp.kron(v, dx) + sp.kron(ad / s, force) + g * sp.kron(fric, gam)).tolil()
    i0 = K
    L[i0, :] = 0
    L[i0, i0] = 1
    L = L.tocsc()
    lu = sl.splu(L)
    V = sp.kron(v, Ik).tocsr()
    b = np.zeros(N * nk, complex)
    b[i0] = 1
    p = lu.solve(b)
    p += lu.solve(b - L @ p)
    vb = (V @ p)[i0].real
    r = -(V @ p - vb * p)
    r[i0] = 0
    q = lu.solve(r)
    q += lu.solve(r - L @ q)
    D = (V @ q)[i0].real
    return vb, D, f * D / vb


def conv(A, g, eps, f, u=None, s=1.0, N=40, K=8, tol=1e-6, Nmax=700, Kmax=70):
    """converged in N and K separately (tol on Q/2), else ok=False"""
    while True:
        N2, K2 = int(N * 1.5), int(K * 1.5)
        old = solve(A, g, eps, f, u, s, N, K)[2]
        r1 = solve(A, g, eps, f, u, s, N2, K)[2]
        r2 = solve(A, g, eps, f, u, s, N, K2)[2]
        e1, e2 = abs(r1 - old), abs(r2 - old)
        if max(e1, e2) < tol:
            r = solve(A, g, eps, f, u, s, N2, K2)
            err = max(e1, e2, abs(r[2] - old))
            return dict(v=r[0], D=r[1], Q=r[2], N=N2, K=K2, err=err, ok=bool(err < 3 * tol))
        if not e1 < tol:
            N = N2
        if not e2 < tol:
            K = K2
        if N * 1.5 > Nmax or K * 1.5 > Kmax:
            return dict(v=None, D=None, Q=None, N=N, K=K, err=float(max(e1, e2)), ok=False)


if __name__ == '__main__':
    G = [('golden1', (1, .4, -.9, 1.6), .9157851), ('const', (1, .4, 0, 1.6), 1.0660903), ('golden3', (1, .2, -.9, 1.0), .9274091)]
    for lab, p, t in G:
        for u, s in ((None, 1.), (0.5 * p[3] / p[1], 1.4)):
            r = conv(*p, u=u, s=s, tol=1e-8)
            print(lab, 'u', u, 's', s, r, 'target', t, 'PASS' if r['ok'] and abs(r['Q'] - t) < 1e-7 else 'FAIL', flush=True)
    print('Einstein limit f=1e-4 (must be 1):', conv(1, .4, -.9, 1e-4, u=0, tol=1e-8))
    print('other sign eps=+.9:', conv(1, .4, .9, 1.6))
