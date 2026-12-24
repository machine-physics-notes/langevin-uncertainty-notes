"""010 (c): thin-zone model again (see zone.py), more paths, and the estimate is given twice: over ALL paths and over the paths that
kept running (displacement above half the mean).  Reason: in zone.py two of 32,000 paths at dt = 0.002 stopped running for a long time
(a particle stalled on the barrier top can sink into a trapped orbit that only grazes the friction zone), which blows up the error bar.
So the low values are properties of a long-lived RUNNING BRANCH, not of the infinite-time limit; this script measures how often it ends.
Usage: python zone2.py OUT.json
"""
import sys, json, time
import numpy as np
import zone
out = sys.argv[1]; w = 0.2; res = []
for (A, c, f) in ((20.0, 1.0, 0.716), (40.0, 1.0, 0.716), (80.0, 1.0, 0.716)):
    p = zone.predict(A, c, f); u = p["u"]; pred = float(p["Qhalf"])*2*u/(2*u - c)
    for dt in (0.003, 0.0015):
        Tt = 400.0; n = 40000
        X1, X2 = zone.sim(n, A, c, w, f, dt, 60.0, Tt, 77 + int(1e5*dt), u - c)
        keep = X2 > 0.5*np.median(X2)
        def est(a, b):
            J = b.mean()/Tt; D = (b.var() - a.var())/Tt
            return f*D/J
        def with_se(a, b, m=40):
            bs = np.array([est(a[k::m], b[k::m]) for k in range(m)])
            return float(est(a, b)), float(bs.std(ddof=1)/m**0.5)
        qa = with_se(X1, X2); qr = with_se(X1[keep], X2[keep])
        r = dict(A=A, c=c, f=f, dt=dt, paths=n, T=Tt, stopped_paths=int((~keep).sum()), Qhalf_all=qa[0], se_all=qa[1],
                 Qhalf_running=qr[0], se_running=qr[1], v=float(X2.mean()/Tt), corrected_prediction=pred)
        res.append(r); print(r, flush=True)
        json.dump(res, open(out, "w"), indent=1)
