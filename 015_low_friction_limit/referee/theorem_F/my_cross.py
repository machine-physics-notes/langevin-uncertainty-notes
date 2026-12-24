"""Referee: last zero of Q/2 - 1 in F for the example of the text (V = 1.5 cos x, c = 1 + 0.7 sin x) against 8|m|/(g <C^2>) (text) and the larger root of <C^2> f^2 + 8 m f + 4 (3<V^2> - <cV^2>) = 0, f = g F.
 Then a dense scan for the profile with m < 0 that never crosses, and the minimum of (Q/2-1) F^2/g^2 against the three-term formula."""
import numpy as np
from scipy.optimize import brentq
from my_solver import solve, X as x
V, dV, c = 1.5*np.cos(x), -1.5*np.sin(x), 1 + 0.7*np.sin(x)
C2, m, d3 = 0.245, -0.525, 2.25
root = lambda s: (-8*m + s*np.sqrt(64*m*m - 16*C2*d3))/(2*C2)
print(f'three-term roots f = g F: {root(-1):.3f}, {root(1):.3f};  two-term balance of the text: {8*abs(m)/C2:.3f}')
for g in (0.5, 0.3, 0.2, 0.1):
    q = lambda F: (solve(dV, c, g, F, 14, 26)[2] - 1)*F**2/g**2
    last = brentq(q, 9.0/g, 25.0/g, xtol=1e-4/g)
    first = brentq(q, 1.8/g if g < 0.45 else 4.5, 6.0/g, xtol=1e-4/g)
    print(f'   g = {g}: relation fails for F between {first:.2f} and {last:.2f}, that is g F between {g*first:.3f} and {g*last:.3f}', flush=True)
V, dV, c = np.cos(x), -np.sin(x), 1 + 0.15*np.sin(x) + 0.8*np.cos(2*x)
C2, m, d3 = 0.15**2/2 + 0.8**2/8, -0.045, 1.5 - (0.5 + 0.8*0.25)
print(f'profile N: <C^2> = {C2:.5f}, m = {m}, 3<V^2>-<cV^2> = {d3:.3f}; three-term formula, minimum over f of (Q/2-1) F^2/g^2: {C2 - 4*m*m/d3:.4f} at f = {-d3/m:.1f}; text: change of sign at f = {8*abs(m)/C2:.2f}')
for g in (0.4, 0.2, 0.1):
    Fs = np.exp(np.linspace(np.log(1.2), np.log(1000/g*0.1), 28))
    r = np.array([(solve(dV, c, g, F, 14, 30)[2] - 1)*F**2/g**2 for F in Fs])
    i = r.argmin(); print(f'   g = {g}: smallest (Q/2-1) F^2/g^2 on {len(Fs)} forces F = {Fs[0]:.1f} .. {Fs[-1]:.0f}: {r[i]:+.4f} at g F = {g*Fs[i]:.1f}; all positive: {bool((r > 0).all())}', flush=True)
