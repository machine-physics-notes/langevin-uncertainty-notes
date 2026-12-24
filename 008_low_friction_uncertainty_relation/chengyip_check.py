"""Main-session check (2026-12-23): Cheng and Yip, Physica D 297 (2015), Theorem 5.1, eqs. 5.15-5.18, evaluated at beta = 1 for V = -cos q,
against note 008's reduced-process mean velocity (out_lowfric_driven.txt: <v>/F = 0.134216, 0.152009, 0.254735 at F = 0.5, 1, 2).
Own quadrature; shares no code with lowfric_driven.py."""
import numpy as np
from scipy import integrate, special

def S(z):   # int_{-pi}^{pi} sqrt(2 z + 2 cos q) dq = 4 sqrt(2(z+1)) E(k), k^2 = 2/(z+1)
    return 4 * np.sqrt(2 * (z + 1)) * special.ellipe(2 / (z + 1))
def T(z):   # int dq / sqrt(2 z + 2 cos q) = 4 K(k) / sqrt(2(z+1))
    return 4 * special.ellipk(2 / (z + 1)) / np.sqrt(2 * (z + 1))
def gfun(z):
    return integrate.quad(lambda s: 2 * np.pi / S(s), 1, z, epsabs=1e-13, epsrel=1e-13)[0]

beta = 1.0
C0 = np.sqrt(2 * np.pi) / (2 * np.sqrt(beta)) * 2 * np.pi * special.i0(beta)
for F0 in (0.5, 1.0, 2.0):
    C1 = integrate.quad(lambda z: T(z) * np.exp(-beta * z) * (np.cosh(beta * F0 * gfun(z)) - 1), 1, 60, epsabs=1e-13, epsrel=1e-11, limit=400)[0]
    C2 = integrate.quad(lambda z: 2 * np.pi * np.exp(-beta * z) / S(z) * np.cosh(beta * F0 * gfun(z)), 1, 60, epsabs=1e-13, epsrel=1e-11, limit=400)[0]
    print('F0 %.1f  Cheng-Yip V_F/F0 = %.6f' % (F0, 2 * np.pi * C2 / (C0 + C1)))
