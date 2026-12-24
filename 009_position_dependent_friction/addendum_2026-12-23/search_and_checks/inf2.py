"""010, main session: WIDER search for the lowest Q/2 = f D/<v> with position-dependent friction (follows inf1.py, whose
best points ran into the bound A <= 6).  Family: V = sum_{m=1..3} (a_m cos mx + b_m sin mx) with b_1 = 0 (fixes the origin),
gam = exp(kap cos(x - x0))/I0(kap).  Bounds: |a_m|,|b_m| <= amax/m, kap <= 8, g in 0.1..6, f in 0.2..fmax.
Every point on TWO truncations (N,K) = (70,20) and (96,30); rejected unless Q agrees to 4e-3 relative (the Hermite convergence of Q is erratic at the 2e-3 level near the optimum, see out_convergence_b.txt; final points are checked by simulation).
Usage: python inf2.py SEED OUTFILE AMAX FMAX [x0 file with a start point]
"""
import sys, json, time
import numpy as np
from scipy.special import ive
from scipy.optimize import differential_evolution
sys.path.insert(0, r"../../code_referee")
import spec

def fourier(p, K):
    a1, a2, b2, a3, b3, kap, x0 = p[:7]
    V = {1: a1/2, -1: a1/2, 2: (a2 - 1j*b2)/2, -2: (a2 + 1j*b2)/2, 3: (a3 - 1j*b3)/2, -3: (a3 + 1j*b3)/2}
    G = {}; i0 = ive(0, kap)
    for m in range(-K, K+1):
        c = ive(abs(m), kap)/i0
        if abs(c) > 1e-14: G[m] = c*np.exp(-1j*m*x0)
    return V, G

def qhalf(p, N, K):
    g = np.exp(p[7]); f = p[8]
    V, G = fourier(p, K); c = f/g
    for _ in range(4):
        th, res, _p = spec.cum(V, G, g, f, N=N, K=K, c=c, order=2)
        if abs(th[1]-c) < 0.05: break
        c = th[1]
    return f*th[2]/th[1], th[1], th[2]

def resolved(p):
    try:
        q1, v1, d1 = qhalf(p, 70, 20); q2, v2, d2 = qhalf(p, 96, 30)
    except Exception:
        return None
    if not (np.isfinite(q1) and np.isfinite(q2)) or v2 <= 0 or d2 <= 0: return None
    if abs(q1-q2) > 4e-3*abs(q2) or abs(v1-v2) > 1e-3*abs(v2): return None
    return q2, v2, d2

def obj(p):
    r = resolved(p)
    return 3.0 if r is None else r[0]

if __name__ == "__main__":
    seed = int(sys.argv[1]); out = sys.argv[2]; amax = float(sys.argv[3]); fmax = float(sys.argv[4])
    t0 = time.time()
    bounds = [(0, amax), (-amax/2, amax/2), (-amax/2, amax/2), (-amax/3, amax/3), (-amax/3, amax/3), (0, 8), (-np.pi, np.pi),
              (np.log(0.1), np.log(6.0)), (0.2, fmax)]
    log = []
    def cb(xk, convergence=None):
        log.append([time.time()-t0, float(obj(xk))] + [float(z) for z in xk])
        json.dump({"log": log}, open(out, "w"), indent=1)
    init = "latinhypercube"
    r = differential_evolution(obj, bounds, seed=seed, popsize=10, maxiter=45, tol=1e-7, polish=False, callback=cb, init=init)
    fine = None
    try: fine = [float(qhalf(r.x, N, K)[0]) for (N, K) in ((96, 30), (120, 36), (150, 44))]
    except Exception as e: fine = repr(e)
    json.dump({"best_Q_half": float(r.fun), "x": [float(z) for z in r.x], "names": "a1 a2 b2 a3 b3 kap x0 log_g f",
               "three_grids": fine, "nfev": int(r.nfev), "seconds": time.time()-t0, "log": log}, open(out, "w"), indent=1)
    print(json.dumps({"best": float(r.fun), "x": [float(z) for z in r.x], "fine": fine, "nfev": int(r.nfev)}))
