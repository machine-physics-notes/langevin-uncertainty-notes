"""Driven case: extrapolate the full solver (the earlier note code) to zero friction with polynomials in sqrt(g); compare with lowfric_driven.py.  V = cos x."""
import numpy as np, glob, re
from lowfric_driven import driven
rows = {}
for fn in glob.glob('out_lowgd_cos_F*_g*.txt'):
    last = open(fn).read().strip().splitlines()[-1]; m = re.search(r'F ([\d.]+) g ([\d.]+) .*<v>/F ([\d.]+) Q/2 ([\d.]+) unresolved ([\d.e+-]+)', last)
    rows.setdefault(float(m.group(1)), []).append((float(m.group(2)), float(m.group(3)), float(m.group(4)), float(m.group(5))))
for F in sorted(rows):
    r = np.array(sorted(rows[F])); s = np.sqrt(r[:, 0]); d = driven([(1., 0.)], F)
    print('F', F, 'reduced model: <v>/F %.6f  Q/2 %.5f' % (d['Lam1'] / F, d['halfQ']), '| solver g values', r[:, 0].tolist(), 'Q/2', r[:, 2].tolist(), 'worst unresolved %.0e' % r[:, 3].max())
    for npts in (3, 4, 5):
        if npts > len(r): continue
        for deg in (1, 2):
            a = np.polyfit(s[:npts], r[:npts, 1], deg)[-1]; b = np.polyfit(s[:npts], r[:npts, 2], deg)[-1]
            print('   smallest %d points, degree %d in sqrt(g): <v>/F -> %.5f (%+.2f%%)   Q/2 -> %.5f (%+.2f%%)' % (npts, deg, a, 100 * (a * F / d['Lam1'] - 1), b, 100 * (b / d['halfQ'] - 1)))
