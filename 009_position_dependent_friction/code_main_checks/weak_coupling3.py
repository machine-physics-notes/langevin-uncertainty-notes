# Main-session check 3, 2026-12-23: second-order coefficients a, c, d extrapolated to zero size (Richardson in s^2, three sizes),
# and the test that the mode-1 / mode-2 mixing seen in check 2 is a third-order term (it must halve when the size halves).
import sys, json
sys.path.insert(0, '../code_referee')
from spec import cum
lines = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); lines.append(s)
def mode(n, A, const=0.0):
    d = {n: A / 2, -n: A / 2}
    if const: d[0] = const
    return d
def l4(V, G, g, N, K):
    return cum(V, G, g, 0, N, K)[0][4]
def form(g, s, N, K):
    one = {0: 1.0}
    a = l4(mode(1, s), one, g, N, K) / s**2
    d = l4({1: 0j}, mode(1, s, 1.0), g, N, K) / s**2
    pp = l4(mode(1, s), mode(1, s, 1.0), g, N, K) / s**2
    pm = l4(mode(1, s), mode(1, -s, 1.0), g, N, K) / s**2
    return a, (pp - pm) / 2, d
def rich(g, s, N, K):
    f1 = form(g, s, N, K); f2 = form(g, s / 2, N, K); f3 = form(g, s / 4, N, K)
    r1 = [(4 * y - x) / 3 for x, y in zip(f1, f2)]          # removes s^2
    r2 = [(4 * y - x) / 3 for x, y in zip(f2, f3)]
    r3 = [(16 * y - x) / 15 for x, y in zip(r1, r2)]        # removes s^4
    return r3, [abs(u - v) for u, v in zip(r3, r2)]
out = {}
for g, N, s in ((0.05, 400, 0.004), (0.1, 260, 0.008), (0.2, 160, 0.008), (0.3, 120, 0.016), (0.5, 90, 0.016), (1.0, 60, 0.016), (2.0, 50, 0.016),
                (4.0, 40, 0.016), (8.0, 40, 0.016), (16.0, 40, 0.016)):
    (a, c, d), err = rich(g, s, N, 8)
    disc = c * c - 4 * a * d
    roots = ((-c - disc**0.5) / (2 * a), (-c + disc**0.5) / (2 * a)) if disc > 0 else None
    P('g', g, 'a', '%.10g' % a, 'c', '%.10g' % c, 'd', '%.10g' % d, 'extrap. change', ['%.1e' % e for e in err], 'disc/a^2', '%.6g' % (disc / a**2),
      'g^4 disc/a^2', '%.5g' % (g**4 * disc / a**2), 'roots', roots, 'roots/g', None if roots is None else (roots[0] / g, roots[1] / g),
      'min lam4/b^2', '%.6g' % (d - c * c / (4 * a)), 'g^3 a', '%.6g' % (g**3 * a), 'g a', '%.6g' % (g * a))
    out[str(g)] = dict(a=a, c=c, d=d, err=err, disc=disc, roots=roots)
for s in (0.02, 0.01, 0.005):
    mix = l4(mode(1, s), mode(2, s, 1.0), 1.0, 70, 14) / s**2
    a_1 = l4(mode(1, s), {0: 1.0}, 1.0, 70, 14) / s**2
    d_2 = l4({1: 0j}, mode(2, s, 1.0), 1.0, 70, 14) / s**2
    P('mixing g=1 s', s, 'difference', mix - a_1 - d_2, 'difference/s', (mix - a_1 - d_2) / s)
json.dump(out, open(r'out_weak_coupling3.json', 'w'), indent=1)
open(r'out_weak_coupling3.txt', 'w').write('\n'.join(lines) + '\n')
