"""Low-friction (energy-diffusion) limit of the displacement cumulants, 1D periodic potential, period L = 2 pi, m = T = 1.
As g -> 0:  D -> Lam2/g,  lam4 -> Lam4/g^3  (kappa4 = 24 lam4).  See THEORY.md for the derivation.
  J(E) = int_0^L sqrt(2(E-V)) dx,  T(E) = J'(E)  for E > U = max V  (running states)
  Lam2 = (2 L^2/Z) int_U^inf e^{-E}/J dE,   Z = sqrt(2 pi) int e^{-V} dx
  p(E) = L int_U^E dE'/J,   G(E) = int_E^inf (L^2/J - Lam2 T) e^{-E'} dE'   (theorem: G >= 0)
  Lam4 = (2/Z) int_U^inf (4 p G + G^2 e^E/L) (L/J) dE  +  (Lam2^2/Z) int_{trapped} sum_b M_b(E)^2 e^E / J_b(E) dE
  M_b(E) = equilibrium weight enclosed by the trapped orbit b of energy E,  J_b = its action (full loop).
usage: lowfric.py test | lowfric.py a1 b1 a2 b2 ...
"""
import sys, numpy as np
from scipy.special import erf

L = 2 * np.pi


def pot(V, x):
    return sum(a * np.cos(m * x) + b * np.sin(m * x) for m, (a, b) in enumerate(V, 1)) + 0 * x


def lowfric(V, nx=1 << 15, ne=3000, emin=1e-7, emax=45., detail=False):
    x = L * np.arange(nx) / nx; v = pot(V, x); dx = L / nx
    U = v.max(); Z = np.sqrt(2 * np.pi) * np.exp(-v).sum() * dx
    y = np.linspace(np.log(emin), np.log(emax), ne); E = U + np.exp(y); w = np.exp(y)          # dE = w dy
    J = np.empty(ne); T = np.empty(ne)
    for i in range(0, ne, 64):
        s = np.sqrt(2 * (E[i:i + 64, None] - v[None, :])); J[i:i + 64] = s.sum(1) * dx; T[i:i + 64] = (1 / s).sum(1) * dx
    def cum(f):                                           # int from E[0] to E[i], trapezoid in y
        g = f * w; return np.concatenate([[0.], np.cumsum((g[1:] + g[:-1]) / 2 * (y[1] - y[0]))])
    eE = np.exp(-(E - U))                                 # factor e^{-U} pulled out everywhere: c = L e^{-U} eE
    I2 = cum(eE / J); lam2 = 2 * L * L * np.exp(-U) * I2[-1] / Z
    p = L * cum(1 / J)
    k = (L * L / J - lam2 * T) * eE                       # times e^{-U}
    Gc = cum(k); G = (Gc[-1] - Gc)                        # times e^{-U}
    main = cum((4 * p * G + G * G / (L * eE)) * (L / J))[-1] * np.exp(-U)
    run_mass = 2 * np.exp(-U) * cum(T * eE)[-1]
    # trapped region: energies between min V and U, connected components of {V < E} on the circle
    Et = v.min() + (U - v.min()) * (np.arange(1, 1201) - .5) / 1200; trap = 0.; i0 = int(v.argmax()); vr = np.roll(v, -i0)   # start at the top: no wrap-around
    for e in Et:
        inside = vr < e; edges = np.flatnonzero(np.diff(np.concatenate([[0], inside.astype(int), [0]])))
        tot = 0.
        for a, b in zip(edges[::2], edges[1::2]):
            d = e - vr[a:b]; Jb = 2 * np.sqrt(2 * d).sum() * dx; Mb = (np.exp(-vr[a:b]) * np.sqrt(2 * np.pi) * erf(np.sqrt(d))).sum() * dx
            tot += Mb * Mb / Jb
        trap += tot * np.exp(e)
    trap *= (U - v.min()) / 1200
    trap_mass = (np.exp(-v) * np.sqrt(2 * np.pi) * erf(np.sqrt(U - v))).sum() * dx
    lam4 = 2 * main / Z + lam2 ** 2 * trap / Z
    out = dict(Lam2=lam2, Lam4=lam4, main=2 * main / Z, trap=lam2 ** 2 * trap / Z, Gmin=float(G.min() * np.exp(-U)), G0=float(G[0] * np.exp(-U)),
               G0_expected=lam2 * trap_mass / 2, mass_check=(run_mass + trap_mass) / Z, U=U)
    if detail: out.update(E=E, G=G * np.exp(-U), p=p, J=J, T=T)
    return out


if __name__ == '__main__':
    if sys.argv[1] == 'test':
        for eps in (1e-6, 1e-3):
            print('nearly free, eps', eps, {k: float('%.6g' % v) for k, v in lowfric([(eps, 0.)]).items()}, '(Lam2 -> 1, Lam4 -> 0)')
        for V in ([(1., 0.)], [(2., 0.)], [(1., .4), (-1.2, .9)], [(.5, 0.), (0., 0.), (.5, .2)]):
            for nx, ne in ((1 << 14, 1500), (1 << 15, 3000), (1 << 16, 6000)):
                print('V', V, 'grid', nx, ne, {k: float('%.7g' % v) for k, v in lowfric(V, nx, ne).items()})
    else:
        z = [float(a) for a in sys.argv[1:]]; print(lowfric(list(zip(z[::2], z[1::2]))))
