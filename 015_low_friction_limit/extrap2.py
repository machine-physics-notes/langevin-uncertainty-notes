import re, glob, numpy as np
P = (0.1520091, 0.3436708, 0.6324360, 1.2346052); d = {}
for f in glob.glob('conv_g*.txt'):
    for l in open(f):
        m = re.match(r'g=(\S+) F=(\S+) .*= (.*?)  tail', l)
        if m: d[float(m[1])] = [float(x) for x in m[3].split()]
g = np.array(sorted(d)); Y = np.array([d[a] for a in g]); r = np.sqrt(g); l = np.log(g); print('g', g)
B = {'pure sqrt(g), degree 3': [r**0, r, r**2, r**3], 'with logs: 1, r, r ln g, g ln g, g': [r**0, r, r*l, g*l, g], 'with logs + g^1.5': [r**0, r, r*l, g*l, g, r**3]}
for name, b in B.items():
    X = np.array(b).T; q = X.shape[1]
    for k in (q, q + 1, q + 2, len(g)):
        if k > len(g): continue
        c = np.linalg.lstsq(X[:k], Y[:k], rcond=None)[0][0]
        print(f'{name:38} {k:2} smallest g: ' + ' '.join(f'{x:.5f} ({100*(x/p-1):+.2f}%)' for x, p in zip(c, P)))
