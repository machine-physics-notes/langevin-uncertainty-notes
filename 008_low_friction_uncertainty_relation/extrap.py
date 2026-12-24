"""Extrapolate the full-solver values to zero friction with polynomials in sqrt(g), and compare with lowfric.py."""
import numpy as np
from lowfric import lowfric
data = {'cos x': ([(1., 0.)], [(.003125, .1432326, .1587315), (.00625, .1493971, .1668142), (.0125, .1584002, .1787070), (.025, .1716294, .1963759), (.05, .1913649, .2232128), (.1, .2214118, .2655515), (.2, .2681876, .3376046)]),
        'three-harmonic': ([(.5, 0.), (0., 0.), (.5, .2)], [(.003125, .1492210, .1523972), (.00625, .1553690, .1595197), (.0125, .1650002, .1707144), (.025, .1789592, .1869858), (.05, .2000887, .2116735), (.1, .2359420, .2549062), (.2, .2944373, .3312457)])}
for name, (V, rows) in data.items():
    lf = lowfric(V); r = np.array(rows); s = np.sqrt(r[:, 0])
    print(name, 'formula: Lam2 %.5f Lam4 %.5f' % (lf['Lam2'], lf['Lam4']))
    for npts in (3, 4, 5):
        for deg in (1, 2, 3):
            if deg + 1 > npts: continue
            c2 = np.polyfit(s[:npts], r[:npts, 1], deg)[-1]; c4 = np.polyfit(s[:npts], r[:npts, 2], deg)[-1]
            print('  smallest %d points, degree %d in sqrt(g): g*D -> %.5f (%+.2f%%)   g^3*lam4 -> %.5f (%+.2f%%)' % (npts, deg, c2, 100 * (c2 / lf['Lam2'] - 1), c4, 100 * (c4 / lf['Lam4'] - 1)))
