"""Referee: every intermediate number of the proof of Theorem F, measured with my own operator (variable u = v - F, z = u + k/F) for a profile h that is NOT a multiple of V'.
 Forward: L+ q0 = 0.  Backward: G phi = V' - <V'>, G = (F+u) d_x + force d_u + gamma (d_uu - u d_u)  ->  phi_z = phi_u."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from my_solver import toep, X as x, M
def prim(f):
    a = np.fft.fft(f)/M; q = np.fft.fftfreq(M, 1/M)
    return np.real(np.fft.ifft(np.where(q == 0, 0, a/np.where(q == 0, 1, 1j*q)))*M)
V = 0.7*np.sin(x) - 0.5*np.cos(2*x) + 0.3*np.sin(3*x); dV = 0.7*np.cos(x) + np.sin(2*x) + 0.9*np.cos(3*x)
h = 0.8*np.cos(x) + 0.5*np.sin(x) - 0.6*np.sin(2*x) + 0.4*np.cos(3*x); h -= V*(h*V).mean()/(V*V).mean()
k = prim(h); Mo = prim(V); av = lambda f: f.mean()
VV, kV, kk = av(V*V), av(k*V), av(k*k)
print(f'<h> = {av(h):.1e}, <hV> = {av(h*V):.1e}, <V^2> = {VV:.5f}, <kV> = {kV:.5f}, <k^2> = {kk:.5f}, <hM> = {av(h*Mo):.5f}')
def run(g, F, K=18, N=18):
    n = np.arange(N); a = sp.diags([np.sqrt(n[1:])], [1], format='csr'); A = a.T.tocsr()
    kk_ = np.arange(-K, K+1); d = sp.diags([1j*kk_], [0], format='csr'); In = sp.identity(N, format='csr'); Ix = sp.identity(2*K+1, format='csr')
    gam = g + h/F; frc = -(dV + h)                                   # force on u at u = 0
    i0 = K*N; size = (2*K+1)*N; b = np.zeros(size, complex); b[i0] = 1
    Lp = -(sp.kron(d, F*In + a + A)) + sp.kron(toep(frc, K), A) - sp.kron(toep(gam, K), A@a)
    G = sp.kron(d, F*In + a + A) + sp.kron(toep(frc, K), a) - sp.kron(toep(gam, K), A@a)
    L1 = Lp.tolil(); L1[i0, i0] = 1; q0 = sl.splu(L1.tocsc()).solve(b)
    H = q0.conj()                                                    # stationary mean of f = sum conj(q0) f  (real functions)
    fx = lambda f, vec: np.kron(np.array([ (np.fft.fft(f)/M)[l % M] for l in kk_ ]), vec)
    e = np.eye(N); one, u, u2 = e[0], e[1], e[0] + np.sqrt(2)*e[2]
    mean = lambda vec: (H @ vec).real
    m = lambda f: mean(fx(f, one)); mu = lambda f: mean(fx(f, u))
    mz = lambda f: mu(f) + m(f*k)/F
    mz2 = lambda f: mean(fx(f, u2)) + 2*mu(f*k)/F + m(f*k*k)/F**2
    R = fx(dV, one) - m(dV)*b
    # G phi = R : G has the constant in its kernel (column i0 = 0); fix phi(i0) = 0 by bordering with the solvability vector q0
    B = sp.bmat([[G, sp.csr_matrix(q0.reshape(-1, 1))], [sp.csr_matrix(b.reshape(1, -1)), None]], format='csc')
    phi = sl.splu(B).solve(np.concatenate([R, [0]]))[:-1]
    pz = sp.kron(Ix, a) @ phi
    mult = lambda f, vec: sp.kron(toep(f, K), In) @ vec
    # product of two functions: <f1 f2> through a grid in u
    y, w = np.polynomial.hermite_e.hermegauss(N + 8); w = w/w.sum()
    He = np.zeros((N, len(y))); He[0] = 1; He[1] = y
    for j in range(2, N): He[j] = (y*He[j-1] - np.sqrt(j-1)*He[j-2])/np.sqrt(j)
    wave = np.exp(1j*np.outer(x, kk_)); grid = lambda f: (wave @ f.reshape(2*K+1, N) @ He).real
    H_ = grid(q0)*w[None]/M; c = (gam/g)[:, None]; P = grid(pz)
    ev = lambda f: (H_*f).sum()
    q1 = None
    v1 = F + (H @ fx(np.ones(M), u)).real
    return dict(zV=mz(V)*F, V=m(V)*F**2, zh=mz(h)*F**2, h=m(h)*F**3, z2h=mz2(h)*F**2, kdV=m(k*dV)*F**2, kh=m(k*h)*F**2, zk=mz(k)*F, hV=m(h*V)*F**2,
                c=(ev(c + 0*P) - 1)*F**4, pz=2*ev(c*P)*F**4, pz2=ev(c*P*P)*F**4, gD=(ev(c*(1+P)**2) - 1)*F**4, v=(v1/F - 1)*F**4, dVm=m(dV)*F**3/g, Q=(ev(c*(1+P)**2)*F/v1 - 1)*F**4)
for g in (0.8, 2.0):
    lim = dict(zV=-VV, V=VV+kV, zh=-g*(kk+kV), h=g*(kk+kV), z2h=None, kdV=None, kh=None, zk=-kV, hV=None, c=kk+kV, pz=6*VV+6*kV, pz2=VV, gD=kk+7*kV+7*VV, v=-(VV+kV), dVm=VV+kV, Q=kk+8*kV+8*VV)
    res = {F: run(g, F) for F in (20, 40, 80, 160)}
    print(f'g = {g}')
    for key, lab in dict(zV='<zV>_F F', V='<V>_F F^2', zh='<zh>_F F^2', h='<h>_F F^3', z2h='<z^2 h>_F F^2', kdV="<kV'>_F F^2", kh='<kh>_F F^2', zk='<zk>_F F', hV='<hV>_F F^2', c='(<c>_F-1) F^4', pz='2<c phi_z>_F F^4', pz2='<c phi_z^2>_F F^4', gD='(gD-1) F^4', v='(<v>/F-1) F^4', dVm="<V'>_F F^3/g", Q='(Q/2-1) F^4').items():
        print(f'   {lab:20s}' + '  '.join(f'{res[F][key]:+10.5f}' for F in res) + ('   text: ' + f'{lim[key]:+.5f}' if lim[key] is not None else '   (bounded: O(F^-2))'))
