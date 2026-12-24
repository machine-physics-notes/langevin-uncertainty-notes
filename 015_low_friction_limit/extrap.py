import re, glob, numpy as np
P = {0.5: (0.0671079, 0.1720937, 0.1742911, 0.3011578), 1.0: (0.1520091, 0.3436708, 0.6324360, 1.2346052)}
for F in (0.5, 1.0):
    d = {}
    for f in sorted(glob.glob('full_F*.txt')) + sorted(glob.glob('fine_F*.txt')):     # fine overrides
        for l in open(f):
            m = re.match(r'g=(\S+) F=(\S+) .*= (.*?)  tail', l)
            if m and float(m[2]) == F: d[float(m[1])] = [float(x) for x in m[3].split()]
    g = np.array(sorted(d)); Y = np.array([d[a] for a in g]); print('F', F, 'g', g)
    for n in range(4):
        out = []
        for deg, k in ((2, 4), (3, 5), (3, 6), (4, 6), (4, 7)):
            out.append(np.polyfit(np.sqrt(g[:k]), Y[:k, n], deg)[-1])
        print(f'  Theta{n+1} predicted {P[F][n]:.6f}  fits', ' '.join(f'{x:.5f}' for x in out), '  spread vs predicted %', ' '.join(f'{100*(x/P[F][n]-1):+.2f}' for x in out))
