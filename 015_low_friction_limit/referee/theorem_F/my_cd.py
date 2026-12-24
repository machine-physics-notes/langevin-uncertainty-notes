import numpy as np
from my_solver import solve, X as x
V = np.cos(x) + 0.4*np.sin(2*x); dV = -np.sin(x) + 0.8*np.cos(2*x); c = 1 + 0.6*np.cos(x) + 0.3*np.sin(2*x)
print('README C: 0.97700, 0.97706, 0.97710, 0.97712 at g = 0.1 ... 0.0125 ; reversed 1.0270 at g = 0.05')
print('   ', [round(solve(dV, c, g, 8.0, 20, 40)[2], 5) for g in (0.1, 0.05, 0.025, 0.0125)], round(solve(dV, 2 - c, 0.05, 8.0, 20, 40)[2], 5), ' finer:', [round(solve(dV, c, g, 8.0, 26, 54)[2], 5) for g in (0.1, 0.025)], flush=True)
V = np.cos(x)**7; dV = -7*np.cos(x)**6*np.sin(x); m = (V*V).mean(); c = 0.1 + 0.9*V*V/m
print('README D: ordinary +0.000534 ; varied +0.000022, -0.000027, -0.000039 at g = 0.1, 0.05, 0.025;   <cV> = %.1e, <c> = %.6f, min c = %.3f' % ((c*V).mean(), c.mean(), c.min()))
for K, N in ((26, 34), (34, 44)):
    print('   ', (K, N), [f'{solve(dV, np.ones_like(x), g, 8.0, K, N)[2]-1:+.6f}' for g in (0.1, 0.05, 0.025)], [f'{solve(dV, c, g, 8.0, K, N)[2]-1:+.6f}' for g in (0.1, 0.05, 0.025)], flush=True)
print('   formula of D at F = 8:', f'{8*m/8**4:+.6f} {4*(3*m-(c*V*V).mean())/8**4:+.6f}')
