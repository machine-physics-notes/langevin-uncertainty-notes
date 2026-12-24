"""010 (c), main session: friction concentrated in a thin zone on the barrier top. PREDICTION WRITTEN BEFORE THE SIMULATION RUNS.
Model: dv = (f - V'(x) - Gam(x) v) dt + sqrt(2 Gam(x)) dW,  V = -A cos x (top at x = pi),
       Gam(x) = (c/w)(1 + cos(2 pi (x - pi)/w)) for |x - pi| < w/2 (mod 2 pi), else 0;   int Gam dx = c over a period.
Pencil-and-paper prediction (weak noise, thin zone; u = speed entering the zone):
   each pass:  speed loss c, noise variance s^2 = 2c/u;   steady state  4 pi f = c (2u - c);
   p(x)^2 = (u - c)^2 + 2 A (1 + cos x) + 2 f (x - pi),  T = int dx/p,  dlnT/du = -(u - c) int p^-3 / int p^-1;
   Q/2 = f D/<v>  ->  (2u - c) u (dlnT/du)^2 / 2          (= 1 for free flight with c << u).
If this is right, Q/2 falls like (u^2/(2A))^2 for deep wells: NO positive lower bound in this model class.
It would be refuted by simulated values that stay near 0.6 or above as A grows.
Usage: python zone.py OUT.json
"""
import sys, json, math, time
import numpy as np, numba as nb

def predict(A, c, f):
    u = (4*math.pi*f/c + c)/2
    x = np.linspace(math.pi, 3*math.pi, 200001); xm = 0.5*(x[1:]+x[:-1]); dx = x[1]-x[0]
    p = np.sqrt((u-c)**2 + 2*A*(1+np.cos(xm)) + 2*f*(xm-math.pi))
    T = np.sum(1/p)*dx; dl = -(u-c)*np.sum(p**-3)*dx/T
    return dict(u=u, T=T, v=2*math.pi/T, Qhalf=(2*u-c)*u*dl*dl/2)

@nb.njit(fastmath=True)
def sim(np_, A, c, w, f, dt, burn, T, seed, v0):
    np.random.seed(seed)
    X1 = np.zeros(np_); X2 = np.zeros(np_)
    nb_ = int(burn/dt); n = int(round(T/dt)); h = n//2; tp = 2*math.pi
    for i in range(np_):
        x = math.pi + 0.6*w; v = v0; xs = 0.0; xh = 0.0
        for k in range(nb_+n):
            if k == nb_: xs = x
            if k == nb_+h: xh = x
            v += 0.5*dt*(f - A*math.sin(x)); x += 0.5*dt*v
            d = (x - math.pi) % tp
            if d > math.pi: d -= tp
            if abs(d) < 0.5*w:
                G = (c/w)*(1 + math.cos(tp*d/w))
                e = math.exp(-G*dt); v = e*v + math.sqrt(1 - e*e)*np.random.normal()
            x += 0.5*dt*v; v += 0.5*dt*(f - A*math.sin(x))
        X1[i] = xh - xs; X2[i] = x - xs
    return X1, X2

if __name__ == "__main__":
    out = sys.argv[1]; w = 0.2
    cases = [(0.0, 1.0, 0.716), (5.0, 1.0, 0.716), (20.0, 1.0, 0.716), (40.0, 1.0, 0.716), (20.0, 1.0, 1.035)]
    pred = [dict(A=A, c=c, f=f, w=w, **predict(A, c, f)) for (A, c, f) in cases]
    json.dump({"written_before_simulation": time.strftime("%Y-%m-%d %H:%M:%S"), "prediction": pred}, open(out, "w"), indent=1)
    for p in pred: print("PRED", p, flush=True)
    res = []
    for p in pred:
        for dt in (0.004, 0.002):
            Tt = 400.0; n = 16000
            X1, X2 = sim(n, p["A"], p["c"], w, p["f"], dt, 60.0, Tt, 5 + int(1e4*dt), p["u"] - p["c"])
            def est(a, b):
                J = b.mean()/Tt; D = (b.var() - a.var())/Tt
                return p["f"]*D/J, J, D
            q = est(X1, X2); m = 40
            bs = np.array([est(X1[k::m], X2[k::m])[0] for k in range(m)]); se = bs.std(ddof=1)/m**0.5
            slow = float(np.mean(X2 < 0.5*X2.mean()))
            r = dict(A=p["A"], c=p["c"], f=p["f"], dt=dt, paths=n, T=Tt, Qhalf=float(q[0]), se=float(se), v=float(q[1]), D=float(q[2]),
                     frac_paths_below_half_mean=slow, predicted=p["Qhalf"], predicted_v=p["v"])
            res.append(r); print("SIM", r, flush=True)
            json.dump({"prediction": pred, "simulation": res}, open(out, "w"), indent=1)
