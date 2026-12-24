# Main-session check 6, 2026-12-23: quadrature of the closed forms found by the weak-coupling referee,
#   a = J2/g^7, c = 2 J1/g^5, d = J0/(2 g^3),  J_n = int_0^inf y^n exp(-(y - 1 + e^-y)/g^2) dy,
# against the full-solver extrapolations saved in out_weak_coupling3.json.
import json
import numpy as np
from scipy.integrate import quad
ref = json.load(open(r'out_weak_coupling3.json'))
lines = []
for g in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0):
    W = lambda y: np.exp(-(y - 1 + np.exp(-y)) / g**2)
    up = max(60.0, 60 * g * g)
    J = [quad(lambda y, n=n: y**n * W(y), 0, up, epsabs=0, epsrel=1e-13, limit=400, points=[min(1.0, 3 * g)])[0] for n in range(3)]
    a, c, d = J[2] / g**7, 2 * J[1] / g**5, J[0] / (2 * g**3)
    r = ref[str(g)]
    rel = max(abs(a / r['a'] - 1), abs(c / r['c'] - 1), abs(d / r['d'] - 1))
    disc = J[1]**2 - J[0] * J[2] / 2
    lo, hi = g * g * (-J[1] - disc**0.5) / J[2], g * g * (-J[1] + disc**0.5) / J[2]
    s = 'g %-5s a %.10g c %.10g d %.10g  max rel. diff from full solver %.1e  window A/b %.9f to %.9f  min lam4/b^2 %.7g' % (
        g, a, c, d, rel, lo, hi, d - c * c / (4 * a))
    print(s); lines.append(s)
open(r'out_closed_form_check.txt', 'w').write('\n'.join(lines) + '\n')
