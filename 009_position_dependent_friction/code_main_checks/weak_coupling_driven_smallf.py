# Main-session check 5, 2026-12-23: the driven weak-coupling form at small force. Expectation: (Q/2 - 1)/f^2 tends to the equilibrium form
# (a, c, d) g  (since Q/2 = 1 + f^2 lam4/D + ... and D = 1/g at zeroth order), so the equilibrium window reappears at weak drive.
import sys
sys.path.insert(0, '../code_referee')
from spec import cum
def mode(A, const=0.0):
    d = {1: A / 2, -1: A / 2}
    if const: d[0] = const
    return d
def q(A, b, g, f, N, K):
    th = cum(mode(A), mode(b, 1.0), g, f, N, K)[0]
    return f * th[2] / th[1] - 1.0
def form(g, f, s, N, K):
    al = q(s, 0, g, f, N, K) / s**2
    de = q(0, s, g, f, N, K) / s**2
    pp = q(s, s, g, f, N, K) / s**2
    pm = q(s, -s, g, f, N, K) / s**2
    return al, (pp - pm) / 2, de
lines = []
for g, f, N in ((1.0, 0.05, 60), (1.0, 0.1, 60), (1.0, 0.2, 60), (1.0, 0.3, 60), (0.4, 0.1, 90), (4.0, 0.5, 40)):
    f1 = form(g, f, 0.02, N, 8); f2 = form(g, f, 0.01, N, 8)
    al, be, de = [(4 * y - x) / 3 for x, y in zip(f1, f2)]
    disc = be * be - 4 * al * de
    roots = tuple(float(x) for x in sorted(((-be - disc**0.5) / (2 * al), (-be + disc**0.5) / (2 * al)))) if disc > 0 else None
    s = 'g %s f %s al/f^2 %.6g be/f^2 %.6g de/f^2 %.6g disc %.4g window %s min(Q/2-1)/b^2 %.5g' % (g, f, al / f**2, be / f**2, de / f**2, disc, roots, de - be * be / (4 * al))
    print(s, flush=True); lines.append(s)
open(r'out_weak_coupling_driven_smallf.txt', 'w').write('\n'.join(lines) + '\n')
