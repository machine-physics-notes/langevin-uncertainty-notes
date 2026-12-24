"""Independent checks of one point of the search (010, main session).
(1) the breaker's finite-force solver of note 009 (solver2.driven2: shares no code with spec.py), three truncations;
(2) direct Langevin simulation (BAOAB with the exact Ornstein-Uhlenbeck step at the local friction), two time steps.
Family: V = A cos x + A2 cos 2x, gam = exp(kap cos(x - x0))/I0(kap), friction g gam(x), force f.
Usage: python verify_point.py A A2 kap x0 g f OUT.json [npaths] [T]
"""
import sys, json, math
import numpy as np
import numba as nb
from scipy.special import ive, i0

sys.path.insert(0, r"../../code_search")
import importlib.util
spec_ = importlib.util.spec_from_file_location("solver2", r"../../code_search/solver2.py")
solver2 = importlib.util.module_from_spec(spec_); spec_.loader.exec_module(solver2)

A, A2, kap, x0, g, f = [float(z) for z in sys.argv[1:7]]
out = sys.argv[7]
npaths = int(sys.argv[8]) if len(sys.argv) > 8 else 40000
T = float(sys.argv[9]) if len(sys.argv) > 9 else 300.0
res = {"params": dict(A=A, A2=A2, kap=kap, x0=x0, g=g, f=f)}

# (1) second solver
rows = []
for (M, N) in ((20, 70), (28, 100), (36, 130)):
    V = {1: (A, 0.0), 2: (A2, 0.0)}
    gam = {0: (g, 0.0)}
    for m in range(1, M + 1):
        c = 2 * ive(m, kap) / ive(0, kap)
        if abs(c) > 1e-14:
            gam[m] = (g * c * math.cos(m * x0), g * c * math.sin(m * x0))
    cc = f / g
    for _ in range(3):
        J, D, tail = solver2.driven2(V, gam, f, M=M, N=N, c=cc)
        if abs(J - cc) < 0.05:
            break
        cc = J
    rows.append(dict(M=M, N=N, v=J, D=D, Qhalf=f * D / J, tail=tail))
    print(rows[-1], flush=True)
res["solver2"] = rows


# (2) simulation
@nb.njit(fastmath=True)
def sim(np_, A, A2, kap, x0, g, f, dt, burn, T, seed, norm):
    np.random.seed(seed)
    X1 = np.zeros(np_); X2 = np.zeros(np_)
    nb_ = int(burn / dt); n = int(round(T / dt)); h = n // 2
    for i in range(np_):
        x = 2 * np.pi * np.random.random(); v = np.random.normal() + f / g; xs = 0.0; xh = 0.0
        for k in range(nb_ + n):
            if k == nb_:
                xs = x
            if k == nb_ + h:
                xh = x
            F = A * math.sin(x) + 2 * A2 * math.sin(2 * x) + f
            v += 0.5 * dt * F; x += 0.5 * dt * v
            c = math.exp(-g * math.exp(kap * math.cos(x - x0)) / norm * dt)
            v = c * v + math.sqrt(1 - c * c) * np.random.normal()
            x += 0.5 * dt * v
            F = A * math.sin(x) + 2 * A2 * math.sin(2 * x) + f
            v += 0.5 * dt * F
        X1[i] = xh - xs; X2[i] = x - xs
    return X1, X2


sims = []
for dt in (0.02, 0.01):
    X1, X2 = sim(npaths, A, A2, kap, x0, g, f, dt, 40.0, T, 11 + int(1000 * dt), float(i0(kap)))

    def est(a, b):
        J = b.mean() / T
        D = (b.var() - a.var()) / T          # variance growth over the second half: 2 D (T/2)
        return f * D / J, J, D

    q = est(X1, X2)
    nb_ = 40
    bs = np.array([est(X1[k::nb_], X2[k::nb_])[0] for k in range(nb_)])
    se = bs.std(ddof=1) / nb_ ** 0.5
    sims.append(dict(dt=dt, paths=npaths, T=T, Qhalf=float(q[0]), se=float(se), v=float(q[1]), D=float(q[2])))
    print(sims[-1], flush=True)
res["simulation"] = sims
json.dump(res, open(out, "w"), indent=1)
