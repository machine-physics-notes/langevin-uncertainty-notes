"""Direct simulation: V = 2 cos x, friction g (1 + e sin x), force g F.  Q/2 = F g D / <v>, 2 D from the growth of Var(Y) between two times.
Splitting B A O A B with the exact O step at frozen x (noise depends on x only)."""
import sys, time
import numpy as np
import numba as nb


@nb.njit(parallel=True, fastmath=True)
def sim(n, g, e, A, F, dt, nburn, nseg, nper, seed):
    out = np.empty((n, nseg))
    f = g * F
    for i in nb.prange(n):
        np.random.seed(seed + i)
        x = np.random.random() * 2 * np.pi
        v = F + np.random.normal()
        y = 0.0
        a = f + A * np.sin(x)
        for s in range(-1, nseg):
            m = nburn if s < 0 else nper
            for _ in range(m):
                v += 0.5 * dt * a
                x += 0.5 * dt * v
                y += 0.5 * dt * v
                gam = g * (1 + e * np.sin(x))
                q = np.exp(-gam * dt)
                v = q * v + np.sqrt(1 - q * q) * np.random.normal()
                x += 0.5 * dt * v
                y += 0.5 * dt * v
                if x > 1e3:
                    x -= 2 * np.pi * np.floor(x / (2 * np.pi))
                a = f + A * np.sin(x)
                v += 0.5 * dt * a
            if s < 0:
                y = 0.0
            else:
                out[i, s] = y
    return out


def main():
    nb.set_num_threads(2)
    g, A, F = 1.25, 2.0, 4.0
    e, dt, n, seed = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    per = int(round(8.0 / dt))
    sim(2, g, e, A, F, dt, 2, 6, 2, 1)
    t0 = time.time()
    y = sim(n, g, e, A, F, dt, int(round(10.0 / dt)), 6, per, seed)
    t = 8.0 * np.arange(1, 7)
    v = y[:, -1].mean() / t[-1]
    # slope of the variance between the first and the last time, error from 40 blocks
    est = []
    for b in np.array_split(np.arange(n), 40):
        z = y[b]
        d2 = (z[:, -1].var(ddof=1) - z[:, 0].var(ddof=1)) / (t[-1] - t[0])
        est.append((z[:, -1].mean() / t[-1], d2 / 2))
    est = np.array(est)
    D = est[:, 1].mean()
    q = g * F * D / v
    err = g * F * est[:, 1].std(ddof=1) / np.sqrt(40) / v
    print(f'e = {e}, dt = {dt}, n = {n}, seed = {seed}: <v>/F = {v/F:.5f} +- {est[:,0].std(ddof=1)/np.sqrt(40)/F:.5f}   Q/2 = {q:.4f} +- {err:.4f}   {time.time()-t0:.0f}s')


main()
