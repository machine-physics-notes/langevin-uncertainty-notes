"""Low-friction limit WITH a constant force f = g F (F fixed, g -> 0), 1D periodic potential, period L = 2 pi, m = T = 1.  See THEORY.md.
Reduced process: reversible diffusion on the line p (p = sigma * L int_U^E dE'/J, running states) plus the trapped states attached at p = 0,
weight m(p) e^{F p}, conductance c(p) e^{F p}, c = L e^{-E}.  Predictions as g -> 0:
  <v> -> Lam1(F) = F int c e^{Fp} dp / Z_F
  g * (variance rate / 2) -> Delta(F) = Dirichlet form of the solution of the Poisson equation (explicit quadrature below)
  Q/2 -> F Delta / Lam1          (theorem: >= 1)
usage: lowfric_driven.py test
"""
import sys, numpy as np
from scipy.special import erf
from lowfric import pot, L


def driven(V, F, nx=1 << 15, ne=4000, emin=1e-7):
    x = L * np.arange(nx) / nx; v = pot(V, x); dx = L / nx; U = v.max()
    emax = (abs(F) + 9.) ** 2 / 2 + 10.
    y = np.linspace(np.log(emin), np.log(emax), ne); E = U + np.exp(y); w = np.exp(y); dy = y[1] - y[0]
    J = np.empty(ne); T = np.empty(ne)
    for i in range(0, ne, 64):
        s = np.sqrt(2 * (E[i:i + 64, None] - v[None, :])); J[i:i + 64] = s.sum(1) * dx; T[i:i + 64] = (1 / s).sum(1) * dx
    def cum(f):
        g = f * w; return np.concatenate([[0.], np.cumsum((g[1:] + g[:-1]) / 2 * dy)])
    def tail(f):
        c = cum(f); return c[-1] - c
    p = L * cum(1 / J); eE = np.exp(-(E - U)); eU = np.exp(-U)
    ep, em = np.exp(F * p), np.exp(-F * p)
    trap_mass = (np.exp(-v) * np.sqrt(2 * np.pi) * erf(np.sqrt(U - v))).sum() * dx
    ZF = eU * (cum(T * eE * ep)[-1] + cum(T * eE * em)[-1]) + trap_mass
    lam1 = F * L * L * eU * (cum(eE * ep / J)[-1] + cum(eE * em / J)[-1]) / ZF
    Pm = eU * tail((L + lam1 * T) * eE * em); Pp = eU * tail((L - lam1 * T) * eE * ep)       # flux on the negative / positive branch
    line = (cum(Pp ** 2 / (eE * ep) / J)[-1] + cum(Pm ** 2 / (eE * em) / J)[-1]) / eU
    Et = v.min() + (U - v.min()) * (np.arange(1, 1201) - .5) / 1200; trap = 0.; vr = np.roll(v, -int(v.argmax()))
    for e in Et:
        inside = vr < e; edges = np.flatnonzero(np.diff(np.concatenate([[0], inside.astype(int), [0]]))); tot = 0.
        for a, b in zip(edges[::2], edges[1::2]):
            d = e - vr[a:b]; Jb = 2 * np.sqrt(2 * d).sum() * dx; Mb = (np.exp(-vr[a:b]) * np.sqrt(2 * np.pi) * erf(np.sqrt(d))).sum() * dx; tot += Mb * Mb / Jb
        trap += tot * np.exp(e)
    trap *= (U - v.min()) / 1200
    Delta = (line + lam1 ** 2 * trap) / ZF
    # the lower bound used in the proof: Q/2 >= (F <f~,p>/Lam1)^2
    cp = eU * (cum(eE * ep * p / J)[-1] - cum(eE * em * p / J)[-1]) * L * L; mp = eU * (cum(T * eE * ep * p)[-1] - cum(T * eE * em * p)[-1])
    fp = lam1 / F + F * cp / ZF - lam1 * mp / ZF
    return dict(Lam1=lam1, Delta=Delta, halfQ=F * Delta / lam1, proof_bound=(F * fp / lam1) ** 2, node_jump=float(Pp[0] - Pm[0]), node_jump_expected=lam1 * trap_mass)


if __name__ == '__main__':
    from lowfric import lowfric
    print('free particle:', {k: float('%.6g' % v) for k, v in driven([(1e-9, 0.)], 1.3).items()}, ' (Lam1 = F = 1.3, Delta = 1, halfQ = 1)')
    for V in ([(1., 0.)], [(.5, 0.), (0., 0.), (.5, .2)], [(1., .4), (-1.2, .9)]):
        eq = lowfric(V); print('V', V, 'equilibrium: Lam2 %.6f Lam4/Lam2 %.6f' % (eq['Lam2'], eq['Lam4'] / eq['Lam2']))
        for F in (.02, .05, .1, .25, .5, 1., 1.5, 2., 3., 5.):
            d = driven(V, F); print('  F %5.2f  Lam1/F %.6f  Delta %.6f  Q/2 %.6f  (Q/2-1)/F^2 %.6f  bound used in proof %.6f  node jump %.3e (expected %.3e)' %
                                    (F, d['Lam1'] / F, d['Delta'], d['halfQ'], (d['halfQ'] - 1) / F ** 2, d['proof_bound'], d['node_jump'], d['node_jump_expected']), flush=True)
