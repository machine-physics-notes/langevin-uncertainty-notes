"""Strong drive at a fixed friction: check of Theorem E (PROOF.md, Step 7) on the full dynamics.

    Q/2 - 1 = (g^2 <C^2> - 4 <cV>) / F^2 + O(F^-3),     C' = c - 1,  <C> = 0,  <V> = 0        (friction g c(x), F = force / g)
    g D     = 1 + (g^2 <C^2> - 3 <cV>) / F^2 + O(F^-3),     <v> = F + <cV> / F + O(F^-2)
    constant friction: Q/2 - 1 = 8 <V^2> / F^4 + O(F^-5)    (F.-Y. Kuang, physics-commons issue 6090)
Theorem F: friction g - 4 V'(x)/F, which is not correlated with V, gives Q/2 - 1 = -8 <V^2> / F^4 + O(F^-5) at every friction g,
and friction g (1 + b V/F^2) gives (8 - 4 b) <V^2> / F^4.
Part 4 looks at small friction without correlation, where a rule of thumb (three terms of the same size at fixed f = g F, not a theorem) says
    Q/2 - 1 = ( <C^2> f^2 + 8 m f + 4 (3 <V^2> - <cV^2>) ) / F^4,     m = <VC> + <C^2 V'>.

Solver: in the variable z = v - F + g C(x) the generator is  (F + z - g C) d_x + (U - g z) d_z + g c d_z^2,  U = -V' + g^2 C.  Fourier modes in x times Hermite
functions in z; the stationary law and the Poisson equation are two linear systems.  D is computed twice, from the correlation of the velocity and from
g D = <c (1 + phi_z)^2> with G phi = V' - <V'>; the two must agree.   usage: python strong_drive.py        a few seconds, needs numpy
"""
import numpy as np

L = 2 * np.pi


def fourier(f, K):
    """Coefficients of e^{ikx}, k = -2K .. 2K, of a function given on 256 points."""
    a = np.fft.fft(f) / len(f)
    return {k: a[k % len(f)] for k in range(-2 * K, 2 * K + 1)}


def times(f, K):
    """Matrix of multiplication by f(x) on the modes -K .. K."""
    a = fourier(f, K)
    k = np.arange(-K, K + 1)
    return np.array([[a[int(i - j)] for j in k] for i in k])


def solve(V, dV, c, g, F, K, N):
    x = np.arange(256) * L / 256
    k = np.arange(-K, K + 1)
    a = np.fft.fft(c - 1) / 256
    q = np.fft.fftfreq(256, 1 / 256)
    C = np.real(np.fft.ifft(np.where(q == 0, 0, a / np.where(q == 0, 1, 1j * q))) * 256)                            # C' = c - 1, mean zero
    U = -dV + g * g * C
    n = np.arange(N)
    Z = np.diag(np.sqrt(n[1:]), 1) + np.diag(np.sqrt(n[1:]), -1)                                                    # z
    P = np.diag(np.sqrt(n[1:]), 1)                                                                                  # d/dz on normalised Hermite polynomials
    I, X, d = np.eye(N), np.eye(2 * K + 1), np.diag(1j * k)
    G = (np.kron(F * d - g * times(C, K) @ d, I) + np.kron(d, Z) + np.kron(times(U, K), P) - g * np.kron(X, np.diag(n)) + g * np.kron(times(c - 1, K), P @ P))
    one = np.kron((k == 0) * 1.0, (n == 0) * 1.0).astype(complex)
    h = np.linalg.solve(G.conj().T + np.outer(one, one), one)                                                       # stationary density over (uniform x) x (Gaussian z)
    h = h / np.vdot(one, h)
    v = np.kron((k == 0) * 1.0, F * (n == 0) + (n == 1)).astype(complex) - g * np.kron(times(C, K) @ (k == 0), (n == 0) * 1.0)
    mean = lambda f: np.vdot(h, f).real
    v0 = mean(v)
    poisson = lambda f: np.linalg.solve(G + np.outer(one, h.conj()), f - mean(f) * one)                             # G u = f - <f>, <u> = 0
    # D = - <(v - <v>) u>, G u = v - <v>; the product is taken on a grid
    y, w = np.polynomial.hermite_e.hermegauss(N + 8)
    w = w / w.sum()
    He = np.array([np.polynomial.hermite_e.hermeval(y, np.eye(N)[i]) / np.sqrt(np.prod(np.arange(1.0, i + 1))) for i in range(N)])
    wave = np.exp(1j * np.outer(x, k))
    grid = lambda f: (wave @ f.reshape(2 * K + 1, N) @ He).real
    H = grid(h) * w[None] / 256
    D = -(H * (grid(v) - v0) * grid(poisson(v))).sum()
    force = np.kron(times(dV, K) @ (k == 0), (n == 0) * 1.0).astype(complex)
    slope = grid(np.kron(X, P) @ poisson(force))
    gD = (H * c[:, None] * (1 + slope) ** 2).sum()
    return v0, F - mean(force) / g, g * D, gD, g * F * D / v0


def main():
    x = np.arange(256) * L / 256
    print('1. friction varies: (Q/2 - 1) F^2 against g^2 <C^2> - 4 <cV>')
    cases = [('V = cos x, c = 1 + 0.9 cos x', np.cos(x), -np.sin(x), 1 + 0.9 * np.cos(x), (0.1, 1.0, 2.5, 4.0)),
             ('V = cos x + 0.4 sin 2x, c = 1 + 0.6 cos x + 0.3 sin 2x', np.cos(x) + 0.4 * np.sin(2 * x), -np.sin(x) + 0.8 * np.cos(2 * x), 1 + 0.6 * np.cos(x) + 0.3 * np.sin(2 * x), (0.3, 1.5, 3.0)),
             ('V = 1.5 cos x, c = 1 + 0.7 sin x (no correlation)', 1.5 * np.cos(x), -1.5 * np.sin(x), 1 + 0.7 * np.sin(x), (0.5, 2.0))]
    for name, V, dV, c, frictions in cases:
        a = np.fft.fft(c - 1) / 256
        q = np.fft.fftfreq(256, 1 / 256)
        C2 = float((abs(a[q != 0]) ** 2 / q[q != 0] ** 2).sum())
        cov = float((c * (V - V.mean())).mean())
        edge = f'changes sign at g = {2 * np.sqrt(cov / C2):.4f}' if cov > 1e-12 else 'positive at every friction'
        print(f'   {name}: <cV> = {cov:.4f}, <C^2> = {C2:.4f}, {edge}')
        for g in frictions:
            row, worst = [], 0.0
            for F in (20, 40, 80):
                v0, v1, D1, D2, q2 = solve(V, dV, c, g, F, 10, 14)
                worst = max(worst, abs(v0 - v1) / v0, abs(D1 - D2) / D1)
                row.append((q2 - 1) * F * F)
            last = solve(V, dV, c, g, 80, 13, 18)[4]
            print(f'      g = {g:3.1f}: ' + '  '.join(f'{r:+.4f}' for r in row) + f'  at F = 20, 40, 80 -> rule {g * g * C2 - 4 * cov:+.4f}   (finer grid at F = 80: {(last - 1) * 6400:+.4f}; two ways to <v> and D agree within {worst:.0e})')
    print('2. constant friction: (Q/2 - 1) F^4 against 8 <V^2>, and the two parts (<v>/F - 1) F^4 -> -<V^2>, (g D - 1) F^4 -> 7 <V^2>')
    for name, V, dV in (('V = cos x', np.cos(x), -np.sin(x)), ('V = cos x + 0.4 sin 2x', np.cos(x) + 0.4 * np.sin(2 * x), -np.sin(x) + 0.8 * np.cos(2 * x))):
        m = float((V * V).mean() - V.mean() ** 2)
        for g in (0.2, 1.0, 4.0):
            out = []
            for F in (10, 20, 40):
                v0, _, D1, _, q2 = solve(V, dV, np.ones(256), g, F, 10, 14)
                out.append(f'F = {F}: {(q2 - 1) * F ** 4:.4f} ({(v0 / F - 1) * F ** 4:+.4f}, {(D1 - 1) * F ** 4:+.4f})')
            print(f'      {name}, g = {g:3.1f}: ' + '   '.join(out) + f'   rule {8 * m:.4f} ({-m:+.4f}, {7 * m:+.4f})')
    print('3. friction that is not correlated with the potential: Q/2 of the full dynamics at a moderate force, on two grids')
    for name, a, b, g, F in (('V = 2 cos x, c = 1 + 0.9 sin x', 2.0, 0.9, 1.25, 4.0), ('V = 2 cos x, c = 1 (control)', 2.0, 0.0, 1.25, 4.0), ('V = cos x, c = 1 + 0.9 sin x', 1.0, 0.9, 0.875, 4.0)):
        out = [solve(a * np.cos(x), -a * np.sin(x), 1 + b * np.sin(x), g, F, K, N) for K, N in ((9, 26), (11, 34))]
        print(f'      {name}, g = {g}, F = {F}: ' + '  '.join(f'{o[4]:.7f}' for o in out) + f'   (two ways to <v> and D agree within {max(max(abs(o[0] - o[1]) / o[0], abs(o[2] - o[3]) / o[2]) for o in out):.0e})')
    print("   friction g - 4 V'/F: (Q/2 - 1) F^4 against -8 <V^2>, and the two parts (<v>/F - 1) F^4 -> 3 <V^2>, (g D - 1) F^4 -> -5 <V^2>")
    for name, V, dV in (('V = cos x', np.cos(x), -np.sin(x)), ('V = cos x + 0.4 sin 2x', np.cos(x) + 0.4 * np.sin(2 * x), -np.sin(x) + 0.8 * np.cos(2 * x))):
        m = float((V * V).mean() - V.mean() ** 2)
        for g in (0.5, 1.0, 3.0):
            out = []
            for F in (15, 30, 60):
                v0, _, D1, _, q2 = solve(V, dV, 1 - 4 * dV / (g * F), g, F, 10, 14)
                out.append(f'F = {F}: {(q2 - 1) * F ** 4:+.4f} ({(v0 / F - 1) * F ** 4:+.4f}, {(D1 - 1) * F ** 4:+.4f})')
            print(f'      {name}, g = {g:3.1f}: ' + '   '.join(out) + f'   rule {-8 * m:+.4f} ({3 * m:+.4f}, {-5 * m:+.4f})')
    print('   friction g (1 + b V/F^2): (Q/2 - 1) F^4 against (8 - 4 b) <V^2>')
    for name, V, dV in (('V = cos x', np.cos(x), -np.sin(x)), ('V = cos x + 0.4 sin 2x', np.cos(x) + 0.4 * np.sin(2 * x), -np.sin(x) + 0.8 * np.cos(2 * x))):
        m = float((V * V).mean() - V.mean() ** 2)
        for g, b in ((1.0, 1.0), (1.0, 2.5), (0.5, 4.0), (3.0, 4.0)):
            out = [f'F = {F}: {(solve(V, dV, 1 + b * V / F ** 2, g, F, 10, 14)[4] - 1) * F ** 4:+.4f}' for F in (20, 40, 80)]
            print(f'      {name}, g = {g:3.1f}, b = {b:3.1f}: ' + '   '.join(out) + f'   rule {(8 - 4 * b) * m:+.4f}')
    print('4. small friction, no correlation: where Q/2 - 1 changes sign, in f = g F, against the zeros of <C^2> f^2 + 8 m f + 4 (3 <V^2> - <cV^2>)')
    V, dV = 1.5 * np.cos(x), -1.5 * np.sin(x)
    for s in (0.7, -0.7):
        c, C = 1 + s * np.sin(x), -s * np.cos(x)
        C2, m, d = float((C * C).mean()), float((V * C).mean() + (C * C * dV).mean()), float(4 * (3 * (V * V).mean() - (c * V * V).mean()))
        name = f'V = 1.5 cos x, c = 1 {s:+.1f} sin x: <C^2> = {C2:.4f}, m = {m:+.4f}, last term {d:.2f}'
        disc = 16 * m * m - C2 * d
        if m < 0 < disc:
            zeros = [(-4 * m + t * np.sqrt(disc)) / C2 for t in (-1, 1)]
            print(f'      {name}: zeros {zeros[0]:.3f} and {zeros[1]:.3f}')
            for g in (0.4, 0.2, 0.1):
                found = []
                for z in zeros:
                    lo, hi = 0.8 * z, 1.25 * z
                    sign = lambda f: solve(V, dV, c, g, f / g, 12, 24)[4] > 1
                    a = sign(lo)
                    if a == sign(hi):
                        found.append('none near it')
                        continue
                    for _ in range(12):
                        mid = (lo + hi) / 2
                        lo, hi = (mid, hi) if sign(mid) == a else (lo, mid)
                    found.append(f'{(lo + hi) / 2:.3f}')
                print(f'         g = {g}: the full dynamics changes sign at f = ' + ' and '.join(found))
        else:
            low = [min((solve(V, dV, c, g, f / g, 12, 24)[4] - 1) * (f / g) ** 4 for f in np.exp(np.linspace(np.log(1.5), np.log(40), 14))) for g in (0.4, 0.2, 0.1)]
            print(f'      {name}: no positive zero; smallest (Q/2 - 1) F^4 at 14 values of f from 1.5 to 40: ' + ', '.join(f'{t:+.2f}' for t in low) + ' at g = 0.4, 0.2, 0.1')


if __name__ == '__main__':
    main()
