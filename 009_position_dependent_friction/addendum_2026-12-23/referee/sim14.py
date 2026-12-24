"""Direct Langevin of K1 / K4. BAOAB-like: half kick, half drift, exact OU at local friction, half drift, half kick."""
import numpy as np, numba as nb, sys, time
from scipy.special import i0
nb.set_num_threads(4)
@nb.njit(parallel=True)
def sim(n, dt, nburn, nseg, nper, f, a1, a2, g, k, c, x0, v0, seed):
    X = np.zeros((nseg+1, n)); VF = np.zeros((nseg+1, n)); vmin = np.zeros(n)
    I = 1.0/1.0
    for i in nb.prange(n):
        np.random.seed(seed+i)
        x = x0; v = v0; lo = 1e9
        for s in range(-nburn, nseg*nper+1):
            if s >= 0 and s % nper == 0:
                X[s//nper, i] = x; VF[s//nper, i] = v
            v += .5*dt*(f+a1*np.sin(x)+2*a2*np.sin(2*x)); x += .5*dt*v
            e = np.exp(-g*np.exp(k*np.cos(x-c))*dt)
            v = e*v+np.sqrt(1-e*e)*np.random.normal()
            x += .5*dt*v; v += .5*dt*(f+a1*np.sin(x)+2*a2*np.sin(2*x))
    return X, VF
def analyse(X, seg, f, tag):
    nseg = X.shape[0]-1; t = seg*nseg; n = X.shape[1]
    d = X[-1]-X[0]; v = d.mean()/t
    # D from variance growth with subtraction of the intercept, jackknife over 50 blocks of particles
    def est(Y):
        d1 = (Y[nseg//4]-Y[0]); d2 = Y[-1]-Y[0]
        vb = d2.mean()/t; D = (d2.var()-d1.var())/(2*(t-seg*(nseg//4)))
        return np.array([vb, D, f*D/vb])
    full = est(X); B = np.array_split(np.arange(n), 50)
    jk = np.array([est(np.delete(X, b, axis=1)) for b in B]); se = np.sqrt(49/50*((jk-jk.mean(0))**2).sum(0))
    lag = [(X[m]-X[0]).var()/(2*seg*m) for m in range(1, nseg+1)]
    print(tag, 'v,D,Q/2=', np.round(full, 5), 'se', np.round(se, 5), 'var/(2t):', np.round(lag[::max(1, nseg//8)], 4), flush=True)
if __name__ == '__main__':
    f = 4.87826; k = 3.03792; g = 1.27357/i0(k)
    for dt in (.02, .01, .005):
        t0 = time.time(); seg = 5.; n = 40000
        X, V = sim(n, dt, int(60/dt), 32, int(seg/dt), f, 5.42893, .61144, g, k, .80945, 0., 4.6, 1000)
        analyse(X, seg, f, f'K1 dt={dt}')
        h = np.histogram(V.ravel(), bins=[-9, -4, -2, 0, 1, 2, 3, 4, 5, 6, 7, 8, 12])[0]/V.size
        print('   P(v bins)', np.round(h, 5), f'{time.time()-t0:.0f}s', flush=True)
    for v0 in (4.6, 0.):       # start in the run or at rest in the local well, if any
        t0 = time.time()
        X, V = sim(20000, .01, 1000, 32, 1000, f, 5.42893, .61144, g, k, -.80945, 0. if v0 else 3.9, v0, 5000)
        analyse(X, 10., f, f'K4 start v0={v0}')
        dd = np.diff(X, axis=0)/10.
        print('   mean 10-unit velocity by segment', np.round(dd.mean(1)[::4], 3), 'frac slow(<1)', np.round((dd < 1).mean(1)[::4], 4), f'{time.time()-t0:.0f}s')
        # variance growth conditional on never having a slow segment
        ok = (dd > 1).all(0); print('   never-slow n=', ok.sum(), flush=True)
        for m in (4, 8, 16):
            okm = (dd[:m] > 1).all(0); Y = X[:, okm]
            if okm.sum() > 100:
                a = (Y[m//2]-Y[0]).var(); b = (Y[m]-Y[0]).var(); vb = (Y[m]-Y[0]).mean()/(10*m)
                print('   running-only T=', 10*m, 'n', okm.sum(), 'v', round(vb, 4), 'Q/2', round(f*(b-a)/(2*5*m)/vb, 4))
