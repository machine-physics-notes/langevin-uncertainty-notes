"""010 (c): main-session check, by brute-force Langevin simulation (zone.sim), of the referee's lowest TRUE long-time values.
Referee's construction: zone width w < 2 asin(f/A), so that the top of the tilted potential lies outside the friction zone and no
trapped orbit can be reached. Referee (own code, flights by quadrature): c = 1, f = 0.716: Q/2 = 0.131 at A = 200, 0.092 at A = 1000.
Usage: python zone3.py OUT.json
"""
import sys, json, math
import numpy as np, zone
out = sys.argv[1]; res = []
c, f = 1.0, 0.716; u = (4*math.pi*f/c + c)/2
for (A, dt, n, Tt, burn) in ((200.0, 1e-4, 6000, 120.0, 20.0), (200.0, 5e-5, 3000, 120.0, 20.0)):
    w = 0.9*2*math.asin(f/A)
    X1, X2 = zone.sim(n, A, c, w, f, dt, burn, Tt, 301 + int(1e6*dt), u - c)
    def est(a, b):
        J = b.mean()/Tt; D = (b.var() - a.var())/Tt
        return f*D/J
    m = 30; bs = np.array([est(X1[k::m], X2[k::m]) for k in range(m)])
    r = dict(A=A, w=w, c=c, f=f, dt=dt, paths=n, T=Tt, Qhalf=float(est(X1, X2)), se=float(bs.std(ddof=1)/m**0.5), v=float(X2.mean()/Tt),
             stopped_paths=int((X2 < 0.5*np.median(X2)).sum()), referee=0.131)
    res.append(r); print(r, flush=True); json.dump(res, open(out, "w"), indent=1)
