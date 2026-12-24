# Main-session check, 2026-12-23. Uses the referee's solver (code_referee/spec.py).
# Question: for V = A cos x and friction g (1 + b cos x), is the equilibrium fourth-cumulant coefficient lam4 a quadratic form
#   lam4 = a(g) A^2 + c(g) A b + d(g) b^2 + (fourth order)
# when A and b are both small, and does that form already go negative?
# Prediction fixed before running: if the form is indefinite (c^2 > 4 a d), lam4 < 0 for A/b between the two roots of
#   a r^2 + c r + d = 0, at every small size. The window found by the referee at g = 1, b = 0.9 was -A in about 0.3 to 0.55.
import sys, json
import numpy as np
sys.path.insert(0, '../code_referee')
from spec import cum, cos

def lam4(A, b, g, N, K):
    th = cum(cos(A), cos(b, 1), g, 0, N, K)[0]
    return th[4], th[2]

out = {}
lines = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); lines.append(s)

for g in (0.3, 0.5, 1.0, 2.0, 4.0):
    rec = {}
    for (N, K) in ((40, 20), (60, 30)):
        s = 0.02
        a = lam4(s, 0, g, N, K)[0] / s**2
        d = lam4(0, s, g, N, K)[0] / s**2
        pp = lam4(s, s, g, N, K)[0] / s**2
        pm = lam4(s, -s, g, N, K)[0] / s**2
        c = (pp - pm) / 2
        chk = (pp + pm) / 2 - a - d          # should vanish if the quadratic form is exact at this order
        disc = c * c - 4 * a * d
        roots = None
        if disc > 0 and a != 0:
            r1 = (-c - disc**0.5) / (2 * a); r2 = (-c + disc**0.5) / (2 * a)
            roots = (r1, r2)
        rec[f'{N},{K}'] = dict(a=a, c=c, d=d, check=chk, disc=disc, roots=roots)
        P('g', g, 'N,K', N, K, 'a', a, 'c', c, 'd', d, 'check', chk, 'disc', disc, 'A/b roots', roots)
    out[str(g)] = rec

# scaling test at g = 1: fix the ratio A/b = -0.43/0.9, shrink the size
P('scaling at g=1, A/b = -0.43/0.9: lam4/b^2 against b')
sc = []
for b in (0.9, 0.6, 0.3, 0.1, 0.03):
    A = -0.43 / 0.9 * b
    l4, D = lam4(A, b, 1.0, 80, 26)
    sc.append((b, A, l4, l4 / b**2, D)); P(' b', b, 'A', A, 'lam4', l4, 'lam4/b^2', l4 / b**2, 'D', D)
out['scaling_g1'] = sc
# ratio scan at small size, g = 1
P('ratio scan at g=1, b=0.05: lam4/b^2 against r=A/b')
rs = []
for r in (-1.2, -1.0, -0.8, -0.7, -0.6, -0.5, -0.4, -0.3, -0.2, -0.1, 0.0, 0.2, 0.5, 1.0):
    l4, D = lam4(r * 0.05, 0.05, 1.0, 60, 26)
    rs.append((r, l4 / 0.05**2)); P(' r', r, 'lam4/b^2', l4 / 0.05**2)
out['ratio_scan_g1'] = rs
json.dump(out, open(r'out_weak_coupling.json', 'w'), indent=1)
open(r'out_weak_coupling.txt', 'w').write('\n'.join(lines) + '\n')
