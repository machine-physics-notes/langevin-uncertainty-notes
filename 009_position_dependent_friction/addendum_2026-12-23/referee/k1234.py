from spec import *
import time
def run(name, dV, G, f, combos):
    for u, M, N in combos:
        t = time.time(); q, vb, D, e = Q2(dV, G, f, u, M, N)
        print(f"{name:14s} u={u:<6} M={M} N={N}: <v>={vb:.6f} D={D:.6f} Q/2={q:.6f} sv={e['sv'][0]:.1e},{e['sv'][1]:.1e} tail={e['tail']:.1e} {time.time()-t:.0f}s", flush=True)
V1 = cosV(5.42893, .61144); f1 = 4.87826; g1 = 1.27357; k1 = 3.03792; c1 = .80945
run('K0 free', cosV(0), lambda x: 0*x+.7, 1.3, [(1.5, 21, 12)])
run('K1', V1, vm(g1, k1, c1), f1, [(4.6, 61, 60), (4.6, 81, 100), (4.6, 101, 140), (0., 81, 100), (0., 101, 200), (2.3, 81, 140)])
V2 = cosV(2.09063, .41275)
run('K2', V2, vm(.75589, 2.85666, .89376), 2.33784, [(3., 61, 60), (3., 81, 100), (3., 101, 140), (0., 101, 160)])
run('K3a const', V1, lambda x: 0*x+g1, f1, [(3., 61, 60), (3., 81, 100), (0., 101, 120)])
run('K3b top', V1, vm(g1, k1, 0.), f1, [(3., 61, 80), (3., 81, 120), (0., 101, 160)])
run('K4 mirror', V1, vm(g1, k1, -c1), f1, [(4.6, 61, 80), (4.6, 81, 120), (0., 101, 180)])
