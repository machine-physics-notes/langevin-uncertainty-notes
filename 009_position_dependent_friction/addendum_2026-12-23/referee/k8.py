"""K8/K10: thin friction zone on the barrier top. Full Langevin; dt_in inside (and next to) the zone, dt_out elsewhere (velocity Verlet + exact OU).
Step size depends only on the state at the start of a step; the step is clipped at record times, so records are at exact times."""
import numpy as np, numba as nb, sys, time, json
nb.set_num_threads(4)
TP = 2*np.pi
@nb.njit(parallel=True, fastmath=False)
def sim(n, A, c, w, f, u0, tburn, trec, nrec, din, dout, seed):
    X = np.zeros((nrec+1, n)); vmin = np.full(n, 1e9); trap = np.zeros(n)
    for i in nb.prange(n):
        np.random.seed(seed+i)
        x = -np.pi+TP*np.random.random(); v = np.sqrt(u0*u0+2*A*(1+np.cos(x)))   # energy of the running state, random place
        t = -tburn; r = 0
        a = f-A*np.sin(x)
        while r <= nrec:
            y = x-np.pi; y -= TP*np.floor(y/TP+.5)
            marg = .5*w+abs(v)*dout*1.5
            near = abs(y) < marg
            dt = din if near else dout
            tn = r*trec; last = False
            if t+dt >= tn: dt = tn-t; last = True
            v += .5*dt*a; x += .5*dt*v
            if near:
                y = x-np.pi; y -= TP*np.floor(y/TP+.5)
                if abs(y) < .5*w:
                    G = c/w*(1+np.cos(TP*y/w)); e = np.exp(-G*dt)
                    v = e*v+np.sqrt(1-e*e)*np.random.normal()
                    if r > 0 and v < vmin[i]: vmin[i] = v
            x += .5*dt*v; a = f-A*np.sin(x); v += .5*dt*a
            t += dt
            if last: X[r, i] = x; t = tn; r += 1
    return X, vmin
def Tper(A, f, u, c, m=4000, start=True):
    """flight time of one period begun by entering the zone (thin) with speed u, leaving with u-c."""
    s, wt = np.polynomial.legendre.leggauss(400)
    # y in (0,2pi) from the top; v^2=(u-c)^2+2A(1-cos y)+2 f y ; cluster near both ends
    th = (s+1)/2; z = th*th*th*(10-15*th+6*th*th); dz = 30*th*th*(1-th)**2
    y = TP*z; v = np.sqrt((u-c)**2+2*A*(1-np.cos(y))+2*f*y)
    return (wt/2*TP*dz/v).sum()
def laws(A, f, c):
    u = (4*np.pi*f/c+c)/2; h = 1e-4*u
    L = (np.log(Tper(A, f, u+h, c))-np.log(Tper(A, f, u-h, c)))/(2*h)*u
    corr = (2*u-c)*np.log(u/(u-c))/(2*c)
    return u, TP/Tper(A, f, u, c), L*L, L*L*corr
def est(X, trec, f):
    m = X.shape[0]-1; h = m//2; T = trec*m
    def e(Y):
        d1 = Y[h]-Y[0]; d2 = Y[m]-Y[0]; vb = d2.mean()/T
        return np.array([vb, f*(d2.var()-d1.var())/(2*trec*(m-h))/vb])
    full = e(X); jk = np.array([e(np.delete(X, b, axis=1)) for b in np.array_split(np.arange(X.shape[1]), 50)])
    return full, np.sqrt(49/50*((jk-jk.mean(0))**2).sum(0))
def go(A, c, w, f, n, din, dout, T=400., burn=60., nrec=16, seed=1):
    t0 = time.time(); u, vl, L2, L2c = laws(A, f, c)
    X, vm = sim(n, A, c, w, f, u, burn, T/nrec, nrec, din, dout, seed)
    d = np.diff(X, axis=0)/(T/nrec); slow = (d < .3*vl)
    full, se = est(X, T/nrec, f); ok = ~slow.any(0); fo, so = est(X[:, ok], T/nrec, f)
    print(f'A={A} c={c} w={w} f={f} u={u:.2f} n={n} dt={din:.1e}/{dout:.1e} T={T}: law={L2:.4f} (with (c/u)^2 correction {L2c:.4f}) v law {vl:.3f} | v={full[0]:.4f} Q/2={full[1]:.4f}+-{se[1]:.4f} | stalled frac={1-ok.mean():.2e}; excluding: Q/2={fo[1]:.4f}+-{so[1]:.4f} min v in zone={vm.min():.2f}  {time.time()-t0:.0f}s', flush=True)
if __name__ == '__main__':
    f = .716
    for A in (0., 5., 20., 40.): go(A, 1., .2, f, 8000, 1e-3, 4e-3)
    for A in (0., 5., 20., 40.): go(A, 1., .2, f, 8000, 5e-4, 2e-3, seed=10**6)
