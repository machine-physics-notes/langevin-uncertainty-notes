import numpy as np
from my_solver import solve, X as x, M
def prim(f):
    a = np.fft.fft(f)/M; q = np.fft.fftfreq(M, 1/M)
    return np.real(np.fft.ifft(np.where(q == 0, 0, a/np.where(q == 0, 1, 1j*q)))*M)
V = 0.7*np.sin(x) - 0.5*np.cos(2*x) + 0.3*np.sin(3*x); dV = 0.7*np.cos(x) + np.sin(2*x) + 0.9*np.cos(3*x); VV = (V*V).mean()
print('F1: friction g - a V\'/F, (Q/2-1) F^4/<V^2> against a^2 - 8a + 8  (zero at 1.17157, 6.82843), g = 1.3')
for a in (1.0, 1.1716, 1.3, 2.0, 4.0, 6.0, 6.7, 7.0):
    r = [(solve(dV, 1 - a*dV/(1.3*F), 1.3, F, 16, 16)[2] - 1)*F**4/VV for F in (40, 80, 160)]
    print(f'   a = {a}: ' + '  '.join(f'{t:+.4f}' for t in r) + f'   rule {a*a - 8*a + 8:+.4f}')
print('Extension: friction g (1 + b V/F^2), (Q/2-1) F^4/<V^2> against 8 - 4 b; and with (1 + b V/F^1.5)')
for g in (0.4, 1.3, 3.0):
    for b in (1.0, 2.5, 4.0):
        r = [(solve(dV, 1 + b*V/F**2, g, F, 16, 16)[2] - 1)*F**4/VV for F in (20, 40, 80)]
        print(f'   g = {g}, b = {b}: ' + '  '.join(f'{t:+.4f}' for t in r) + f'   rule {8 - 4*b:+.4f}')
print('Theorem E for this V, c = 1 + 0.4 cos x + 0.3 sin 2x - 0.2 cos 3x: order F^-2 and the next order F^-3')
c = 1 + 0.4*np.cos(x) + 0.3*np.sin(2*x) - 0.2*np.cos(3*x); C = prim(c - 1); av = lambda f: f.mean()
cV, C2, m, C3 = av(c*V), av(C*C), av(V*C) + av(C*C*dV), av(C**3)
print(f'   <cV> = {cV:.5f}, <C^2> = {C2:.5f}, m = {m:.5f}, <C^3> = {C3:.6f}')
for g in (0.7, 1.6):
    lead = (cV, g*g*C2 - 3*cV, g*g*C2 - 4*cV); nxt = (-g*m, 7*g*m + 2*g**3*C3, 8*g*m + 2*g**3*C3)
    for F in (40, 80, 160, 320):
        v, D, q = solve(dV, c, g, F, 18, 26); w = (v/F, D, q)
        print(f'   g = {g}, F = {F}: ' + '  '.join(f'{((w[i]-1)*F*F - lead[i])*F:+.4f}' for i in range(3)) + '   text ' + '  '.join(f'{t:+.4f}' for t in nxt))
