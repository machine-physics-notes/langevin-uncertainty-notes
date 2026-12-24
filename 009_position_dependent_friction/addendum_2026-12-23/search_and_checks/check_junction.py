"""Main-session check of the junction agent's headline numbers with the 009 referee's solver (spec.py), which the agent did not use.
Junction of Rudner and Claeson 1978 as converted by the agent: A = 51.859, g = 0.99331, eps = -0.771; V = -A cos x, gam = 1 + eps cos x.
The basis is centred on the running state, so this is the RUNNING-BRANCH value (the locked state is not resolved at A = 52)."""
import sys, numpy as np
sys.path.insert(0, r"../../code_referee")
import spec
A, g, eps = 51.85898918837586, 0.9933142205740539, -0.771
def q(A, g, eps, r, N, K):
    f = r*A; V = {1: -A/2, -1: -A/2}; G = {0: 1.0, 1: eps/2, -1: eps/2}
    c = f/g
    for _ in range(4):
        th, res, _ = spec.cum(V, G, g, f, N=N, K=K, c=c, order=2)
        if abs(th[1]-c) < 0.02: break
        c = th[1]
    return f*th[2]/th[1], th[1], th[2]
for r, ref in ((1.0, 0.9729376763), (0.6, 0.9343621733), (0.5, 0.9138960139), (0.4, 0.8870329266)):
    row = [r, ref]
    for (N, K) in ((80, 24), (110, 32), (140, 40)):
        try: row.append(round(float(q(A, g, eps, r, N, K)[0]), 7))
        except Exception as e: row.append(repr(e)[:40])
    print(row, flush=True)
# the agent's high-bias form: Q/2 = 1 + (2 A eps + eps^2 g^2/2)/F^2, F = f/g  (sign convention V = -A cos x)
for (A2, g2, e2, f2) in ((1.0, 0.4, -0.9, 8.0), (2.0, 1.0, -0.5, 30.0), (0.5, 2.0, -1.0, 40.0), (0.05, 1.0, -0.9, 20.0)):
    F = f2/g2; qq = q(A2, g2, e2, f2/A2, 70, 16)[0]
    print("high-bias", A2, g2, e2, f2, "solver (Q/2-1)F^2 =", round((qq-1)*F*F, 5), " formula", round(2*A2*e2 + e2*e2*g2*g2/2, 5))
