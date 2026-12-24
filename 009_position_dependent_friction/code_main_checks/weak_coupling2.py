# Main-session check 2, 2026-12-23: the weak-coupling quadratic form over a wider friction range, with size and truncation tests,
# a second Fourier mode, and the prediction that different modes do not mix at second order.
import sys, json
import numpy as np
sys.path.insert(0, '../code_referee')
from spec import cum, cos
lines = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); lines.append(s)
P('cos(.9,1) =', cos(.9, 1), ' cos(-.43) =', cos(-.43))

def mode(n, A, const=0.0):
    d = {n: A / 2, -n: A / 2}
    if const: d[0] = const
    return d

def l4(V, G, g, N, K):
    return cum(V, G, g, 0, N, K)[0][4]

def form(g, n, s, N, K):
    one = {0: 1.0}
    a = l4(mode(n, s), one, g, N, K) / s**2
    d = l4({1: 0j}, mode(n, s, 1.0), g, N, K) / s**2
    pp = l4(mode(n, s), mode(n, s, 1.0), g, N, K) / s**2
    pm = l4(mode(n, s), mode(n, -s, 1.0), g, N, K) / s**2
    c = (pp - pm) / 2
    return a, c, d, (pp + pm) / 2 - a - d

out = {}
for g, trunc in ((0.05, ((300, 8), (450, 10))), (0.1, ((200, 8), (300, 10))), (0.2, ((120, 8), (180, 10))), (1.0, ((50, 8), (70, 10))),
                 (8.0, ((30, 8), (40, 10))), (16.0, ((30, 8), (40, 10))), (32.0, ((30, 8), (40, 10)))):
    for (N, K) in trunc:
        for s in (0.02, 0.01):
            try:
                a, c, d, chk = form(g, 1, s, N, K)
            except Exception as e:
                P('g', g, 'N,K', N, K, 's', s, 'FAILED', repr(e)); continue
            disc = c * c - 4 * a * d
            roots = None
            if disc > 0:
                roots = ((-c - disc**0.5) / (2 * a), (-c + disc**0.5) / (2 * a))
            rmin = -c / (2 * a); fmin = d - c * c / (4 * a)
            P('g', g, 'Herm,Four', N, K, 's', s, 'a', a, 'c', c, 'd', d, '4th-order check', chk, 'disc/a^2', disc / a**2, 'roots', roots,
              'min over ratio: r', rmin, 'lam4/b^2', fmin)
            out[f'{g}|{N},{K}|{s}'] = dict(a=a, c=c, d=d, chk=chk, disc=disc, roots=roots, rmin=rmin, fmin=fmin)
# second mode at g = 1
for (N, K) in ((50, 10), (70, 14)):
    a, c, d, chk = form(1.0, 2, 0.02, N, K)
    disc = c * c - 4 * a * d
    P('mode 2, g=1', N, K, 'a', a, 'c', c, 'd', d, 'check', chk, 'disc/a^2', disc / a**2)
    out[f'mode2|{N},{K}'] = dict(a=a, c=c, d=d, disc=disc)
# scaling guess for mode n: x' = n x, t' = n t maps mode n at friction g to mode 1 at friction g/n; lam4 has units length^4/time -> n^-4 * n = n^-3
a1, c1, d1, _ = form(0.5, 1, 0.02, 70, 10)
P('mode 1 at g=0.5 divided by 8:', a1 / 8, c1 / 8, d1 / 8, ' (compare with mode 2 at g=1)')
# modes do not mix at second order: V = s cos x with friction 1 + s cos 2x
s = 0.02
mix = l4(mode(1, s), mode(2, s, 1.0), 1.0, 70, 14) / s**2
a_1 = l4(mode(1, s), {0: 1.0}, 1.0, 70, 14) / s**2
d_2 = l4({1: 0j}, mode(2, s, 1.0), 1.0, 70, 14) / s**2
P('mixing test g=1: lam4(V mode 1, friction mode 2)/s^2', mix, 'a_1 + d_2', a_1 + d_2, 'difference', mix - a_1 - d_2)
out['mix'] = dict(mix=mix, a1=a_1, d2=d_2)
json.dump(out, open(r'out_weak_coupling2.json', 'w'), indent=1)
open(r'out_weak_coupling2.txt', 'w').write('\n'.join(lines) + '\n')
