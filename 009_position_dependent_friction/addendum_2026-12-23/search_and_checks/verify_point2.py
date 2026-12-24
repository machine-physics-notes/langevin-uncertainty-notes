"""Independent checks of one point of the wider search inf2.py (010, main session): second solver (breaker's solver2.driven2, shares no
code with spec.py) on three truncations, and direct Langevin simulation at two time steps.
V = a1 cos x + a2 cos 2x + b2 sin 2x + a3 cos 3x + b3 sin 3x, Gam = g exp(kap cos(x - x0))/I0(kap), force f.
Usage: python verify_point2.py POINT.json OUT.json [npaths] [T]      (POINT.json = [a1,a2,b2,a3,b3,kap,x0,log g,f])
"""
import sys, json, math
import numpy as np, numba as nb
from scipy.special import ive, i0
import importlib.util
sp_ = importlib.util.spec_from_file_location("solver2", r"../../code_search/solver2.py")
solver2 = importlib.util.module_from_spec(sp_); sp_.loader.exec_module(solver2)
a1, a2, b2, a3, b3, kap, x0, lg, f = json.load(open(sys.argv[1])); g = math.exp(lg); out = sys.argv[2]
npaths = int(sys.argv[3]) if len(sys.argv) > 3 else 40000
T = float(sys.argv[4]) if len(sys.argv) > 4 else 300.0
res = {"params": dict(a1=a1, a2=a2, b2=b2, a3=a3, b3=b3, kap=kap, x0=x0, g=g, f=f)}
rows = []
for (M, N) in ((24, 80), (32, 110), (40, 140)):
    V = {1: (a1, 0.0), 2: (a2, b2), 3: (a3, b3)}
    gam = {0: (g, 0.0)}
    for m in range(1, M+1):
        c = 2*ive(m, kap)/ive(0, kap)
        if abs(c) > 1e-14: gam[m] = (g*c*math.cos(m*x0), g*c*math.sin(m*x0))
    cc = f/g
    for _ in range(4):
        J, D, tail = solver2.driven2(V, gam, f, M=M, N=N, c=cc)
        if abs(J-cc) < 0.05: break
        cc = J
    rows.append(dict(M=M, N=N, v=float(J), D=float(D), Qhalf=float(f*D/J), tail=float(tail))); print(rows[-1], flush=True)
res["solver2"] = rows

@nb.njit(fastmath=True)
def sim(np_, a1, a2, b2, a3, b3, kap, x0, g, f, dt, burn, T, seed, norm):
    np.random.seed(seed); X1 = np.zeros(np_); X2 = np.zeros(np_)
    nb_ = int(burn/dt); n = int(round(T/dt)); h = n//2
    for i in range(np_):
        x = 2*np.pi*np.random.random(); v = np.random.normal() + f/g; xs = 0.0; xh = 0.0
        for k in range(nb_+n):
            if k == nb_: xs = x
            if k == nb_+h: xh = x
            F = f + a1*math.sin(x) + 2*a2*math.sin(2*x) - 2*b2*math.cos(2*x) + 3*a3*math.sin(3*x) - 3*b3*math.cos(3*x)
            v += 0.5*dt*F; x += 0.5*dt*v
            c = math.exp(-g*math.exp(kap*math.cos(x-x0))/norm*dt)
            v = c*v + math.sqrt(1-c*c)*np.random.normal()
            x += 0.5*dt*v
            F = f + a1*math.sin(x) + 2*a2*math.sin(2*x) - 2*b2*math.cos(2*x) + 3*a3*math.sin(3*x) - 3*b3*math.cos(3*x)
            v += 0.5*dt*F
        X1[i] = xh-xs; X2[i] = x-xs
    return X1, X2
sims = []
for dt in (0.008, 0.004):
    X1, X2 = sim(npaths, a1, a2, b2, a3, b3, kap, x0, g, f, dt, 40.0, T, 21+int(1e4*dt), float(i0(kap)))
    def est(a, b):
        J = b.mean()/T; D = (b.var()-a.var())/T
        return f*D/J, J, D
    q = est(X1, X2); m = 40
    bs = np.array([est(X1[k::m], X2[k::m])[0] for k in range(m)]); se = bs.std(ddof=1)/m**0.5
    sims.append(dict(dt=dt, paths=npaths, T=T, Qhalf=float(q[0]), se=float(se), v=float(q[1]), D=float(q[2]),
                     slow_paths=int((X2 < 0.5*np.median(X2)).sum()))); print(sims[-1], flush=True)
res["simulation"] = sims
json.dump(res, open(out, "w"), indent=1)
