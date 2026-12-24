"""Referee C spectral solver.  x: M equispaced collocation points (M odd), v = u + w: normalised Hermite h_n(w), n=0..N-1.
generator on g=sum g_n(x)h_n(w):
 (Lg)_n = u g_n' + sqrt(n) g_{n-1}' + sqrt(n+1)[ g_{n+1}' + (F - Gam u) g_{n+1} ] - n Gam g_n ,  F=f-V'
Discrete stationary state = left null vector of the same matrix, so duality is exact.
"""
import numpy as np
from scipy.special import i0

def dmat(M):
    j = np.arange(M); d = j[:, None]-j[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        D = 0.5*(-1.0)**d/np.sin(np.pi*d/M)
    D[np.arange(M), np.arange(M)] = 0
    return D

def solve(dV, Gam, f, u, M, N):
    """returns <v>, D, extra. Block elimination from n=N-1 down to 0."""
    x = 2*np.pi*np.arange(M)/M; d = dmat(M); G = Gam(x); F = f-dV(x)
    I = np.eye(M)
    up = d+np.diag(F-G*u)              # times sqrt(n+1): couples n -> n+1
    # S_n = A_n - U_n S_{n+1}^{-1} Lo_{n+1},  Lo_{n+1}=sqrt(n+1) d, U_n = sqrt(n+1) up
    S = [None]*N; X = [None]*N; Y = [None]*N
    S[N-1] = u*d-(N-1)*np.diag(G)
    for n in range(N-2, -1, -1):
        Si = np.linalg.inv(S[n+1])
        X[n+1] = Si@d*np.sqrt(n+1)     # S^{-1} Lo
        Y[n+1] = np.sqrt(n+1)*up@Si    # U S^{-1}
        S[n] = u*d-n*np.diag(G)-np.sqrt(n+1)*up@X[n+1]
    # left null vector p: p_0 S_0 = 0, p_{n+1} = -p_n Y_{n+1}
    U, s, Vt = np.linalg.svd(S[0])
    p = np.zeros((N, M)); p[0] = U[:, -1]/U[:, -1].sum()
    for n in range(N-1): p[n+1] = -p[n]@Y[n+1]
    vb = u+p[1].sum()
    # corrector L g = -(v - vb): rhs_0 = -(u-vb), rhs_1=-1
    r = np.zeros((N, M)); r[0] = vb-u; r[1] = -1
    q = r.copy()
    for n in range(N-2, -1, -1): q[n] = r[n]-Y[n+1]@q[n+1]
    g = np.zeros((N, M)); g[0] = np.linalg.lstsq(S[0], q[0], rcond=1e-13*0+s[-2]/s[0]*0.5)[0]
    for n in range(N-1): g[n+1] = np.linalg.solve(S[n+1], q[n+1])-X[n+1]@g[n]
    # D = <(v-vb) g> = sum_n p_n [ (u-vb) g_n + (w g)_n ]
    sn = np.sqrt(np.arange(N))[:, None]
    wg = np.zeros_like(g); wg[1:] += sn[1:]*g[:-1]; wg[:-1] += sn[1:]*g[1:]
    D = (p*((u-vb)*g+wg)).sum()
    # second expression: D = <Gam (d_v g)^2> (identity <g(-L)g>), checks the solve
    dg = np.zeros_like(g); dg[:-1] = sn[1:]*g[1:]
    # evaluate by Gauss quadrature-free recursion is skipped; report sv ratio
    return vb, D, dict(x=x, p=p, sv=(s[-1]/s[0], s[-2]/s[0]), tail=float(np.abs(p[-1]).max()))

def cosV(a1, a2=0.): return lambda x: -a1*np.sin(x)-2*a2*np.sin(2*x)      # V=a1 cos x + a2 cos 2x
def vm(g, k, c): return lambda x: g*np.exp(k*np.cos(x-c))/i0(k)
def Q2(dV, G, f, u, M, N):
    vb, D, e = solve(dV, G, f, u, M, N)
    return f*D/vb, vb, D, e
