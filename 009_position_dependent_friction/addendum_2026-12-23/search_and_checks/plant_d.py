"""Truth values for the controls and the planted false claim given to the fresh referee of point d (010 c, pre-reset run 00:17 UTC).
Main-session solver only (breaker's solver2.driven2). Variations of point d: friction-peak position x0, constant friction, kappa.
Usage: python plant_d.py   (writes out_plant_d.txt)
"""
import json, math
import importlib.util
from scipy.special import ive
sp_ = importlib.util.spec_from_file_location("solver2", r"../../code_search/solver2.py")
solver2 = importlib.util.module_from_spec(sp_); sp_.loader.exec_module(solver2)
a1, a2, b2, a3, b3, kap, x0, lg, f = json.load(open(r"point_d.json"))
g = math.exp(lg)
V = {1: (a1, 0.0), 2: (a2, b2), 3: (a3, b3)}


def run(kap_, x0_, g_, f_, M, N):
    gam = {0: (g_, 0.0)}
    if kap_ > 0:
        for m in range(1, M+1):
            c = 2*ive(m, kap_)/ive(0, kap_)
            if abs(c) > 1e-14: gam[m] = (g_*c*math.cos(m*x0_), g_*c*math.sin(m*x0_))
    cc = f_/g_
    for _ in range(6):
        J, D, tail = solver2.driven2(V, gam, f_, M=M, N=N, c=cc)
        if abs(J-cc) < 0.05: break
        cc = J
    return float(J), float(D), float(f_*D/J), float(tail)


cases = [("point d", kap, x0, g, f),
         ("constant friction g", 0.0, 0.0, g, f),
         ("x0 + 0.3", kap, x0+0.3, g, f),
         ("x0 - 0.3", kap, x0-0.3, g, f),
         ("x0 + 0.15", kap, x0+0.15, g, f),
         ("x0 - 0.15", kap, x0-0.15, g, f),
         ("mirrored x0 -> -x0", kap, -x0, g, f),
         ("kappa halved", kap/2, x0, g, f),
         ("force +5%", kap, x0, g, 1.05*f),
         ("force -5%", kap, x0, g, 0.95*f),
         ("friction g doubled", kap, x0, 2*g, f),
         ("friction g halved", kap, x0, g/2, f)]
with open(r"out_plant_d.txt", "w") as fh:
    for name, k_, x_, g_, f_ in cases:
        for (M, N) in ((32, 110), (40, 140)):
            try:
                J, D, Q, tail = run(k_, x_, g_, f_, M, N)
                line = f"{name:22s} M={M} N={N} v={J:.6f} D={D:.6f} Qhalf={Q:.6f} tail={tail:.2e}"
            except Exception as e:
                line = f"{name:22s} M={M} N={N} FAILED {type(e).__name__}: {e}"
            print(line, flush=True); fh.write(line + "\n")
