"""Referee: README, part E: 'If friction varies without this correlation, a fixed profile gives Q above 2 in the end ...; at low friction the drive needed for that grows like 1/g.'
Scan F for profiles with <cV> = 0 and m = <VC> + <C^2 V'> negative, zero, positive; report the ranges of F where Q/2 < 1."""
import numpy as np, sys
from my_solver import solve, X as x
def info(V, dV, c):
    a = np.fft.fft(c - 1)/len(x); q = np.fft.fftfreq(len(x), 1/len(x))
    C = np.real(np.fft.ifft(np.where(q == 0, 0, a/np.where(q == 0, 1, 1j*q)))*len(x))
    V = V - V.mean()
    return (c*V).mean(), (C*C).mean(), (V*C).mean() + (C*C*dV).mean(), 3*(V*V).mean() - (c*V*V).mean()
cases = {'A: V=1.5cos x, c=1+0.7sin x': (1.5*np.cos(x), -1.5*np.sin(x), 1 + 0.7*np.sin(x)),
         'B: V=1.5cos x, c=1-0.7sin x': (1.5*np.cos(x), -1.5*np.sin(x), 1 - 0.7*np.sin(x)),
         'Z: V=cos x, c=1+0.9cos 2x': (np.cos(x), -np.sin(x), 1 + 0.9*np.cos(2*x)),
         'N: V=cos x, c=1+0.15sin x+0.8cos 2x': (np.cos(x), -np.sin(x), 1 + 0.15*np.sin(x) + 0.8*np.cos(2*x))}
which = sys.argv[1]; gs = [float(t) for t in sys.argv[2].split(',')]; K, N = int(sys.argv[3]), int(sys.argv[4])
for name, (V, dV, c) in cases.items():
    if name[0] not in which: continue
    cV, C2, m, d3 = info(V, dV, c)
    print(f'{name}: <cV> = {cV:+.2e}, <C^2> = {C2:.4f}, m = {m:+.4f}, 3<V^2>-<cV^2> = {d3:.4f}; two-term balance g F = {8*abs(m)/C2:.2f} (only if m<0); 4 m^2 = {4*m*m:.4f} against <C^2>(3<V^2>-<cV^2>) = {C2*d3:.4f}')
    for g in gs:
        Fs = np.array([1.5, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384])
        row = []
        for F in Fs:
            q = solve(dV, c, g, F, K, N)[2]
            row.append((q - 1))
        print(f'   g = {g}: ' + '  '.join(f'{F:g}:{r*F**2:+.4f}' for F, r in zip(Fs, row)), flush=True)
