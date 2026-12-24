# Main-session check 4, 2026-12-23: the driven uncertainty product at weak coupling.
# For V = A cos x, friction g (1 + b cos x), force f:  Q/2 - 1 = al A^2 + be A b + de b^2 + (fourth order)?  (Q/2 = f D/<v>; equal to 1 at A = b = 0.)
# Prediction fixed before running: from the low-friction formula q(F) = 1 - 4 Cov(gam, V)/F^2 = 1 - 2 A b (g/f)^2, be should be negative and close to
# -2 (g/f)^2 when g is small and f/g large, and the form indefinite there.  Unknown beforehand: whether it is indefinite at moderate f and g.
import sys, json
sys.path.insert(0, '../code_referee')
from spec import cum
lines = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); lines.append(s)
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
out = {}
for g, f, N in ((0.4, 1.6, 90), (0.4, 0.4, 90), (0.4, 0.8, 90), (0.4, 2.4, 100), (0.4, 4.0, 110), (0.1, 1.0, 260), (0.2, 0.6, 160), (1.0, 0.5, 60), (1.0, 1.0, 60), (1.0, 4.0, 70), (1.0, 10.0, 90),
                (4.0, 4.0, 40), (4.0, 16.0, 50), (4.0, 40.0, 70)):
    try:
        f1 = form(g, f, 0.02, N, 8); f2 = form(g, f, 0.01, N, 8); f3 = form(g, f, 0.01, N + 40, 10)
    except AssertionError:
        P('g', g, 'f', f, 'SOLVER REJECTED (unshifted Hermite basis not adequate at this mean velocity); no number'); continue
    al, be, de = [(4 * y - x) / 3 for x, y in zip(f1, f2)]
    disc = be * be - 4 * al * de
    roots = None
    if disc > 0 and al != 0:
        r = sorted(((-be - disc**0.5) / (2 * al), (-be + disc**0.5) / (2 * al))); roots = tuple(r)
    P('g', g, 'f', f, 'al', '%.8g' % al, 'be', '%.8g' % be, 'de', '%.8g' % de, 'low-friction guess for be', '%.6g' % (-2 * (g / f)**2),
      'trunc. change', '%.1e' % max(abs(x - y) for x, y in zip(f2, f3)), 'disc', '%.6g' % disc, 'negative for A/b in' if (roots and al > 0) else 'roots', roots,
      'min (Q/2-1)/b^2', '%.6g' % (de - be * be / (4 * al)) if al > 0 else 'al<=0')
    out[f'{g}|{f}'] = dict(al=al, be=be, de=de, disc=disc, roots=roots)
json.dump(out, open(r'out_weak_coupling_driven.json', 'w'), indent=1)
open(r'out_weak_coupling_driven.txt', 'w').write('\n'.join(lines) + '\n')
