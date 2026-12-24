"""Which sign does the uncertainty product take at low friction and strong drive?   Check of the moment rule (PROOF.md, Step 6) on the reduced process.

    q(F) = lim_{g -> 0} Q/2 = 1 + [2 F Cov(p, r) + E(psi)] / <r>          (identity of note 008, with friction c(x))
    rule: B(z) = <(1 - 2 z V)^(-1/2)> <c (1 - 2 z V)^(1/2)> = 1 + d z^j + ...   gives   q - 1 = 4 j d F^(-2j) + smaller terms.

V has mean zero over the ring.  The energy graph has three parts: orbits that run with the force (s = sqrt(2 E) from the separatrix upwards), orbits that run against it, and
trapped orbits (p = r = 0).  All three are integrated; "right branch only" shows what the first part alone would give.  The trapped part needs a potential with a single well.
r - 1 is taken from B - 1 directly, so that nothing is lost by subtracting numbers close to 1.

usage: python sign_test.py          less than a minute, needs numpy

2026-12-24: an earlier version integrated the right branch only and gave its values as those of the reduced process.  At F = 8 that is wrong in the fourth digit for t = 0, in the third
for t = 9/10, and by a quarter for the last profile, where the main terms cancel (found by a reviewing AI session).
"""
from fractions import Fraction as Fr
from math import comb, erf

import numpy as np

X = np.arange(512) * 2 * np.pi / 512
NODE, WEIGHT = np.polynomial.legendre.leggauss(12)
INTEG = np.array([[np.polynomial.legendre.legval(x, np.polynomial.legendre.legint(np.eye(12)[k], lbnd=-1)) for k in range(12)] for x in NODE]) @ np.linalg.inv(np.polynomial.legendre.legvander(NODE, 11))


def peak(V):
    """Largest value of the potential, best of 65,536 points and then a parabola through its neighbours."""
    h = 2 * np.pi / 65536
    i = int(np.argmax(V(np.arange(65536) * h)))
    a, b, d = (float(V(np.array((i + k) * h))) for k in (-1, 0, 1))
    return b - (d - a) ** 2 / (8 * (a - 2 * b + d))


def orbits(V, c, s):
    """<c root> - 1 and <1/root> - 1 for every s, root = sqrt(1 - V/E); close to the separatrix many more points in x are needed."""
    lift, fall = np.empty_like(s), np.empty_like(s)
    near = s ** 2 / 2 - peak(V)
    for low, high, points in ((-1.0, 1e-6, 262144), (1e-6, 1e-4, 32768), (1e-4, 1e-2, 4096), (1e-2, np.inf, 512)):
        i = np.flatnonzero((near > low) & (near <= high))
        x = np.arange(points) * 2 * np.pi / points
        v, w = V(x), c(x)
        for part in np.array_split(i, max(1, len(i) * points // 4_000_000)):
            u = v[None] / (s[part, None] ** 2 / 2)
            root = np.sqrt(np.maximum(1 - u, 1e-30))
            lift[part] = (w[None] * (-u / (1 + root))).mean(1)
            fall[part] = (u / (root * (1 + root))).mean(1)
    return lift, fall


def well(V, c):
    """Trapped orbits, everything divided by the length of the ring: their weight N(top), and the integral of N(E)^2 / (J(E) e^{-E}), J = 2 int c sqrt(2 (E - V)) dx."""
    x = np.arange(4000) * 2 * np.pi / 4000
    v, fr, top = V(x), c(x), peak(V)
    weight = lambda e: float(np.mean([np.exp(-a) * np.sqrt(2 * np.pi) * erf(np.sqrt(e - a)) for a in v if a < e] or [0]) * np.mean(v < e))
    t, wt = np.polynomial.legendre.leggauss(60)
    E = v.min() + (top - v.min()) * (t + 1) / 2
    J = np.array([2 * (fr * np.sqrt(2 * np.maximum(e - v, 0))).mean() for e in E])
    return weight(top), float((np.array([weight(e) for e in E]) ** 2 / (J * np.exp(-E)) * wt).sum() * (top - v.min()) / 2)


def reduced(V, c, F, trapped, panels=700):
    """q - 1 on the whole graph (trapped = the answer of well()) or on the right branch alone (trapped = None), and the shares of trapped and backward orbits."""
    lo, hi = np.sqrt(2 * peak(V)) * (1 + 1e-11), F + 14.0
    edge = lo + (hi - lo) * np.linspace(0, 1, panels + 1) ** 3
    half = np.diff(edge)[:, None] / 2
    s = (edge[:-1, None] + half + half * NODE).ravel()
    w = (half * WEIGHT).ravel()
    lift, fall = orbits(V, c, s)
    b = lift + fall + lift * fall                                             # B - 1 = 1/r - 1
    r1 = -b / (1 + b)                                                         # r - 1
    dp = 1 / (1 + lift)                                                       # dp/ds = 1 / <c root>

    def before(f, half=half):
        """Integral of f ds from the lower end to every node."""
        f = f.reshape(panels, 12)
        whole = (f * half * WEIGHT).sum(1)
        return (np.concatenate([[0], np.cumsum(whole)[:-1]])[:, None] + half * (f @ INTEG.T)).ravel()

    beyond = lambda f: before(f[::-1], half[::-1])[::-1]                      # from every node to the upper end, added up from there: no digits are lost
    p = before(dp)
    log = -s ** 2 / 2 + F * p
    shift = log.max()
    k = [np.exp(log - shift)]                                                 # weight of the Dirichlet form on the right branch, up to a common factor
    if trapped:
        k.append(np.exp(-s ** 2 / 2 - F * p - shift))                         # and on the left branch
    n = [a * (1 + b) * dp for a in k]                                         # stationary weight per ds: (k / r) dp
    wT, inner = (trapped[0] * np.exp(-shift), trapped[1] * np.exp(-shift)) if trapped else (0.0, 0.0)
    Z = sum((a * w).sum() for a in n) + wT
    r0 = (sum((r1 * a * w).sum() for a in n) - wT) / Z                        # <r> - 1; trapped orbits have r = 0
    p0 = sum(sign * (p * a * w).sum() for sign, a in zip((1, -1), n)) / Z
    cov = (sum(((sign * p - p0) * (r1 - r0) * a * w).sum() for sign, a in zip((1, -1), n)) + p0 * (1 + r0) * wT) / Z
    source = [(r1 - r0) * a for a in n]
    rest = (source[1] * w).sum() - (1 + r0) * wT if trapped else 0.0          # what flows in at the separatrix from the other parts
    flux = np.where(p < p0, -(before(source[0]) + rest), beyond(source[0]))
    energy = (flux ** 2 / k[0] * dp * w).sum()
    if trapped:
        live = k[1] > 1e-280
        energy += ((beyond(source[1]) ** 2)[live] / k[1][live] * dp[live] * w[live]).sum() + (1 + r0) ** 2 * inner
    share = (n[1] * w).sum() / Z if trapped else 0.0
    return (2 * F * cov + F * F * energy / Z) / (1 + r0), wT / Z, share


def germ(V, c, order=6):
    """Taylor coefficients of B."""
    a = [comb(2 * i, i) / 2 ** i for i in range(order + 1)]                   # (1 - 2y)^(-1/2)
    b = [1.0] + [-comb(2 * i, i) / 2 ** i / (2 * i - 1) for i in range(1, order + 1)]
    m, e = [(V ** i).mean() for i in range(order + 1)], [(c * V ** i).mean() for i in range(order + 1)]
    return [sum(a[i] * m[i] * b[k - i] * e[k - i] for i in range(k + 1)) for k in range(order + 1)]


def main():
    V = lambda x: np.cos(x) ** 7
    m, h = Fr(comb(14, 7), 2 ** 14), Fr(comb(28, 14), 2 ** 28)
    crit = 2 * m * m / (h - m * m)
    print('ring of length 2 pi, V = cos(x)^7, friction g c(x), c = 1 - t + t V^2/<V^2>: no correlation of friction and potential, for any t')
    for t in (Fr(0), Fr(9, 10), crit):
        c = lambda x, t=float(t): 1 - t + t * V(x) ** 2 / float(m)
        d = germ(V(X), c(X))
        j = next(i for i in range(1, 7) if abs(d[i]) > 1e-12)
        print(f't = {t}: first nonzero order j = {j}, rule: (q - 1) F^{2 * j} -> {4 * j * d[j]:.4f}')
        trap = well(V, c)
        for F in (8, 10, 12, 16, 24, 32):
            q, wT, wL = reduced(V, c, F, trap)
            right = reduced(V, c, F, None)[0]
            print(f'   F = {F:2d}   q - 1 = {q:+.4e}   (q - 1) F^{2 * j} = {q * F ** (2 * j):+8.4f}   right branch only {right * F ** (2 * j):+8.4f}   shares: trapped {wT:.0e}, backward {wL:.0e}')
    one = lambda x: np.ones_like(x)
    print('control, whole graph, V = cos x, constant friction: q = ' + ', '.join(f'{1 + reduced(np.cos, one, F, well(np.cos, one))[0]:.5f}' for F in (0.5, 1.0, 2.0)) + ' at F = 0.5, 1, 2 (note 008: 1.28222, 2.26086, 8.358)')
    V2, c2 = lambda x: np.cos(x) + 0.4 * np.sin(2 * x), lambda x: 1 + 0.6 * np.cos(x) + 0.3 * np.sin(2 * x)
    print('control, right branch only, V = cos x + 0.4 sin 2x, c = 1 + 0.6 cos x + 0.3 sin 2x (positive correlation, Theorem C):')
    print(f'   F = 8: q = {1 + reduced(V2, c2, 8, None)[0]:.6f}, rule {1 + 4 * germ(V2(X), c2(X))[1] / 64:.6f}; the full dynamics has Q/2 = 0.97712 at g = 0.0125')


if __name__ == '__main__':
    main()
