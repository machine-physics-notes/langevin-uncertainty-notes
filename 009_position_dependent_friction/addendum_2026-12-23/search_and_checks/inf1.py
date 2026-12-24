"""010, main session: how LOW can the uncertainty product Q/2 = f D/<v> go when the friction depends on position?
Model: dv = (f - V'(x) - g gam(x) v) dt + sqrt(2 g gam(x)) dW, gam >= 0 with mean 1.
Family searched: V = A cos x + A2 cos 2x,  gam(x) = exp(kap cos(x - x0)) / I0(kap)   (always positive, mean 1).
Solver: the referee's spectral code of note 009 (skeptic/spec.py). Every point is computed on TWO truncations and
rejected (penalty) unless they agree to 1e-3 relative, because an optimiser exploits unresolved grids.
Usage: python inf1.py SEED OUTFILE
"""
import sys, json, time
import numpy as np
from scipy.special import ive
from scipy.optimize import differential_evolution

sys.path.insert(0, r"../../code_referee")
import spec  # noqa: E402


def fourier(A, A2, kap, x0, K):
    V = {1: A / 2, -1: A / 2, 2: A2 / 2, -2: A2 / 2}
    G = {}
    i0 = ive(0, kap)
    for m in range(-K, K + 1):
        c = ive(abs(m), kap) / i0
        if abs(c) > 1e-14:
            G[m] = c * np.exp(-1j * m * x0)
    return V, G


def qhalf(A, A2, kap, x0, g, f, N, K):
    V, G = fourier(A, A2, kap, x0, K)
    c = f / g
    for _ in range(3):  # recentre the Hermite basis on the mean velocity
        th, res, _p = spec.cum(V, G, g, f, N=N, K=K, c=c, order=2)
        if abs(th[1] - c) < 0.05:
            break
        c = th[1]
    return f * th[2] / th[1], th[1], th[2], res


def resolved(A, A2, kap, x0, g, f):
    try:
        q1, v1, d1, r1 = qhalf(A, A2, kap, x0, g, f, 56, 16)
        q2, v2, d2, r2 = qhalf(A, A2, kap, x0, g, f, 76, 24)
    except Exception:
        return None
    if not (np.isfinite(q1) and np.isfinite(q2)) or v2 <= 0 or d2 <= 0:
        return None
    if abs(q1 - q2) > 1e-3 * abs(q2) or abs(v1 - v2) > 1e-3 * abs(v2):
        return None
    return q2, v2, d2


def obj(p):
    A, A2, kap, x0, lg, f = p
    r = resolved(A, A2, kap, x0, np.exp(lg), f)
    return 3.0 if r is None else r[0]


if __name__ == "__main__":
    seed = int(sys.argv[1]); out = sys.argv[2]
    t0 = time.time()
    # golden checks (note 009, table A1): 0.9157851 and 1.0660903
    V = {1: .5, -1: .5}
    g1 = spec.cum(V, {0: 1, 1: .45, -1: .45}, 0.4, 1.6, N=70, K=20, c=4.0, order=2)[0]
    g2 = spec.cum(V, {0: 1}, 0.4, 1.6, N=70, K=20, c=4.0, order=2)[0]
    gold = [1.6 * g1[2] / g1[1], 1.6 * g2[2] / g2[1]]
    bounds = [(0, 6), (-2, 2), (0, 5), (-np.pi, np.pi), (np.log(0.1), np.log(3.0)), (0.2, 10)]
    log = []

    def cb(xk, convergence=None):
        log.append([time.time() - t0, float(obj(xk))] + [float(z) for z in xk])
        with open(out, "w") as fh:
            json.dump({"gold": gold, "log": log}, fh, indent=1)

    r = differential_evolution(obj, bounds, seed=seed, popsize=12, maxiter=40, tol=1e-6, polish=False, callback=cb,
                               updating="deferred", workers=1)
    A, A2, kap, x0, lg, f = r.x
    fine = None
    try:
        fine = [qhalf(A, A2, kap, x0, np.exp(lg), f, N, K)[0] for (N, K) in ((76, 24), (100, 32), (130, 40))]
    except Exception as e:
        fine = repr(e)
    with open(out, "w") as fh:
        json.dump({"gold": gold, "best_Q_half": float(r.fun), "A": A, "A2": A2, "kap": kap, "x0": x0, "g": float(np.exp(lg)),
                   "f": f, "three_grids": fine, "nfev": int(r.nfev), "seconds": time.time() - t0, "log": log}, fh, indent=1)
    print(json.dumps({"gold": gold, "best": float(r.fun), "x": [float(z) for z in r.x], "fine": fine, "nfev": int(r.nfev)}))
