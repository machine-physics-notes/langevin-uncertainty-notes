"""Lemma 4, part 3 of a round: two copies start at x = 0 with z = -1.5 r and +1.5 r and run with the distance travelled as clock (distance = F s, s <= 1).
Probability that they meet before |z| = 2 r, for growing F.  V = cos x, c = 1 + 0.9 cos x.  Euler steps in s; the step resolves the ring (many steps per lap)."""
import time
import numpy as np
import numba as nb


@nb.njit(parallel=True)
def meet(n, g, e, r, F, steps, seed):
    ok = np.zeros(n)
    clock = np.zeros(n)
    ds = 1.0 / steps
    for i in nb.prange(n):
        np.random.seed(seed + i)
        z1, z2, t1, t2 = -1.5 * r, 1.5 * r, 0.0, 0.0
        for k in range(steps):
            x = F * k * ds
            C = e * np.sin(x)
            U = np.sin(x) + g * g * C
            c = 1 + e * np.cos(x)
            v1, v2 = F + z1 - g * C, F + z2 - g * C
            z1 += F * (U - g * z1) / v1 * ds + np.sqrt(2 * g * c * F / v1 * ds) * np.random.normal()
            z2 += F * (U - g * z2) / v2 * ds + np.sqrt(2 * g * c * F / v2 * ds) * np.random.normal()
            t1 += F / v1 * ds
            t2 += F / v2 * ds
            if z1 >= z2:
                ok[i] = 1
                clock[i] = t1 - t2
                break
            if abs(z1) >= 2 * r or abs(z2) >= 2 * r:
                break
    return ok, clock


nb.set_num_threads(2)
meet(2, 1.0, 0.9, 2.0, 20.0, 10, 1)
t0 = time.time()
for g, r in ((1.0, 2.0), (0.3, 2.0)):
    for F in (20.0, 80.0, 320.0):
        steps = int(max(4000, 40 * F))
        ok, cl = meet(20000, g, 0.9, r, F, steps, 77)
        m = ok > 0
        print(f'g = {g}, r = {r}, F = {F:5.0f}: meeting probability {ok.mean():.4f} +- {ok.std()/np.sqrt(len(ok)):.4f};  difference of the two times at the meeting, r.m.s. {cl[m].std() if m.any() else float("nan"):.4f}   {time.time()-t0:.0f}s', flush=True)
