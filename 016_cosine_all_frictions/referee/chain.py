"""Referee: (a) constants of low2 Step 6 by my own quadrature in (x,v) coordinates, not J/T; (b) every inequality with the true phi (fe.py), random w; (c) C4, C5 numerics."""
import numpy as np, sys
from scipy.integrate import quad
from scipy.special import iv, ellipk, ellipe
from scipy.interpolate import PchipInterpolator, CubicSpline
from fe import FE
I0, I1 = iv(0, 1), iv(1, 1); Zf = 2*np.pi*I0*np.sqrt(2*np.pi)
# F by quadrature of 2pi/J, J by direct x-quadrature (no elliptic formula)
xg = (np.arange(4000) + .5)*np.pi/4000
Jq = lambda E: 2*np.mean(np.sqrt(2*(E - np.cos(xg))))*np.pi
assert abs(Jq(2.) - 4*np.sqrt(6)*ellipe(2/3)) < 1e-6
Jf = lambda E: 4*np.sqrt(2*(E + 1))*ellipe(2/(E + 1))
tt = np.concatenate([[0], np.geomspace(1e-10, 60, 6000)]); from scipy.integrate import cumulative_simpson, solve_ivp
Fv = np.zeros(len(tt)); gx, gw = np.polynomial.legendre.leggauss(6)
for i in range(1, len(tt)): a, b = tt[i-1], tt[i]; Fv[i] = Fv[i-1] + (b - a)/2*np.sum(gw*2*np.pi/Jf(1 + (a + b)/2 + (b - a)/2*gx))
Fi = lambda E: np.interp(E - 1, tt, Fv)*(E > 1)
ak, bk = .1125, .466
def wfun(E): t = E - 1; return np.where(t < 0, -.09 + .27*t + .09*t**2 + .025*t**3, -.81 + .65*t + .72*np.exp(-np.maximum(t, 0)/2))
def wpf(E): t = E - 1; return np.where(t < 0, .27 + .18*t + .075*t**2, .65 - .36*np.exp(-np.maximum(t, 0)/2))
# W = e^E int_E^inf w e^-E' : numeric cumulative from the top
Eg = np.concatenate([-1 + 2*np.linspace(0, 1, 4001)[:-1], 1 + tt[1:]]); 
def Wnum(w):
    out = np.zeros(len(Eg)); acc = 0.; top = Eg[-1]; acc = quad(lambda s: float(w(np.array(top + s)))*np.exp(-s), 0, 60)[0]
    out[-1] = acc
    for i in range(len(Eg) - 2, -1, -1):
        a, b = Eg[i], Eg[i+1]; m = (a + b)/2 + (b - a)/2*gx; out[i] = out[i+1]*np.exp(a - b) + (b - a)/2*np.sum(gw*w(m)*np.exp(a - m))
    return out
Wg = Wnum(wfun); Wi = lambda E: np.interp(E, Eg, Wg)
# phase-space quadrature: x in (0,pi) x4 symmetric quadrants; v split at separatrix 2 sin(x/2)
def ps(fun, nx=400, nv=60):
    X, wx = np.polynomial.legendre.leggauss(nx); X = (X + 1)*np.pi/2; wx = wx*np.pi/2; u, wu = np.polynomial.legendre.leggauss(nv); tot = 0.
    vs = 2*np.sin(X/2)
    q = (u + 1)/2; V = vs[:, None]*(1 - q[None]**3); W = vs[:, None]*3*q[None]**2*wu[None]/2; E = V**2/2 + np.cos(X)[:, None]; tot += np.sum(wx[:, None]*W*np.exp(-E)*fun(E, V, False))
    for lo, hi in ((0, 1.), (1., 3.), (3, 10)):
        r = lo + (hi - lo)*(q**3 if lo == 0 else q); jac = (hi - lo)*(3*q**2 if lo == 0 else 1)*wu/2
        V = vs[:, None] + r[None]; E = V**2/2 + np.cos(X)[:, None]; tot += np.sum(wx[:, None]*jac[None]*np.exp(-E)*fun(E, V, True))
    return 4*tot/Zf
b = lambda E: bk*(E - 1)/(E + 1)**1.5
bp = lambda E: bk/(E + 1)**1.5 - 1.5*bk*(E - 1)/(E + 1)**2.5
JJ = lambda E: np.interp(E, 1 + tt, Jf(1 + tt))
K = dict(one=ps(lambda E, V, o: np.ones_like(E)), Lam=ps(lambda E, V, o: V*Fi(E)), F2=ps(lambda E, V, o: Fi(E)**2), wF=ps(lambda E, V, o: wfun(E)*V*Fi(E)), mean=ps(lambda E, V, o: wfun(E)),
 en=ps(lambda E, V, o: (V*wpf(E))**2), d1=ps(lambda E, V, o: (Wi(E) - (2*np.pi*Wi(E)/JJ(E)*V if o else 0))**2)**.5,
 d2=ps(lambda E, V, o: (Fi(E) + b(E) - ak*V - V**2*(b(E) - bp(E)))**2 if o else (ak*V)**2)**.5)
print({k: round(float(x), 6) for k, x in K.items()})
def uh2(gD):
    x = np.linspace(0, np.pi, 200001); H = np.pi*(gD*I0**2 - 1); f = gD*I0*np.exp(np.cos(x)) - 1 - H*np.sin(x)**2*np.exp(np.cos(x))/(np.pi*I1)
    u = np.concatenate([[0], np.cumsum((f[1:] + f[:-1])/2)*(x[1] - x[0])]); return np.trapezoid(u**2*np.exp(-np.cos(x)), x)/(np.pi*I0), u[-1]
def LB(gD, eta0, g0, C=1.18):
    U = max(uh2(K['Lam'])[0], uh2(gD)[0]); et = np.linspace(0, eta0, 4001); G = K['Lam'] + et; d = K['d1'] + G*K['d2']
    return (2*K['wF'] - K['en'] - 2*G*K['mean'] - G*K['F2'] - 2*G*ak*et - C*et - d**2/(C - G) - 3.5*g0**2*U).min(), U
for g0, gD in ((.0125, .15841), (.05, .191366), (.1, .221412)): print('my bound (3)', g0, LB(gD, gD - K['Lam'], g0), 'u_h end', uh2(gD)[1])
# Lemma constant: smallest eigenvalue of -(p f')' = lam p f, P1 elements in Y=-cos x with weight
n = 4000; xx = np.linspace(0, np.pi, n + 1); Y = -np.cos(xx); mid = (xx[1:] + xx[:-1])/2; m = np.exp(-np.cos(mid))
from scipy.linalg import eigh_tridiagonal
k = m/np.sin(mid)**2/(xx[1]-xx[0]); mass = np.exp(-np.cos(xx[1:-1]))*(xx[1]-xx[0])
dd = (k[1:] + k[:-1])/mass; off = -k[1:-1]/np.sqrt(mass[1:]*mass[:-1]); print('lemma eigenvalue (needs >= 3.24):', eigh_tridiagonal(dd, off, select='i', select_range=(0, 0))[0])
# true-phi checks
rng = np.random.default_rng(1)
for g in (.1, .05, .02):
    F = FE(g, M=20 if g > .03 else 28, p=5); D, l4, _ = F.run(); gD = g*D; G4 = g**3*l4; nx = 256; X = 2*np.pi*np.arange(nx)/nx
    E1 = np.exp(1j*np.outer(X, F.k)); om = np.exp(-np.cos(X)/2)/np.sqrt(I0)
    val = lambda f, B: ((B@f.reshape(F.n, -1))@E1.T).real/om[None]          # (v, x)
    rf = F.ref; eh = g*(F.p1 + rf(F.p1))/2; oh = g*(F.p1 - rf(F.p1))/2; e2 = g*g*(F.p2 + rf(F.p2))/2
    v = F.qv[:, None]; mu = F.qw[:, None]*(np.exp(-np.cos(X))/I0/nx)[None]; E = v**2/2 + np.cos(X)[None]
    oq, eq, ao, ae, ae2 = val(oh, F.B0), val(eh, F.B0), val(oh, F.B1), val(eh, F.B1), val(e2, F.B1); I = lambda f: float((mu*f).sum())
    eta = gD - K['Lam']; y = I(ae**2); sF = np.sign(v)*Fi(E); q = ao - np.where(E > 1, 2*np.pi/JJ(np.maximum(E, 1))*np.abs(v), 0); r = oq - sF
    # <ve,N^-1 ve>: solve K z = V e (odd part) in FE
    from scipy.sparse.linalg import splu
    Kp = (F.m['K'] + sp_eps*F.m['M']) if (sp_eps := 1e-13) else None; Ve = (F.m['V']@eh.reshape(F.n, -1)); z = splu(Kp.tocsc()).solve(Ve.real.astype(float)) + 1j*splu(Kp.tocsc()).solve(Ve.imag.astype(float))
    VE = np.vdot(Ve, z).real; o2_, e2_ = I(oq**2), I(eq**2)
    print(f'g {g} gD {gD:.7f} g3l4 {G4:.6f} | eta {eta:.6f} |q|^2+y {I(q*q)+y:.6f} <1,q> {I(q):.6f} <v,r> {I(v*r):.6f} |r|^2 {I(r*r):.6f} | orth {I(q*np.abs(v)*(E>1)*np.exp(-E)):.1e} | step1 rhs {I(ae2**2)-VE+gD*(e2_-o2_):.6f}')
    print('   e-cost true', VE - gD*e2_, '<=', 1.18*y + 3.5*g*g*uh2(gD)[0], ' <wv,r>', I(wfun(E)*v*r), '>= -d1 s', -K['d1']*I(q*q)**.5, ' <sF,r>', I(sF*r), '<=', ak*eta + K['d2']*I(q*q)**.5)
    worst = 9
    for t in range(200):
        c = rng.normal(size=4)*(0 if t == 0 else .3); w = wfun(E) + c[0]*(E - 1) + c[1]*np.abs(E - 1) + c[2]*np.exp(-E) + c[3]; wp = wpf(E) + c[0] + c[1]*np.sign(E - 1) - c[2]*np.exp(-E)
        rhs = 2*(I(w*v*oq) - gD*I(w)) - I((v*wp)**2) - gD*o2_ - (VE - gD*e2_); worst = min(worst, G4 - rhs)
        if t == 0: print('   bound (1) with report w', rhs)
    print('   min over 200 random w of g3l4 - bound(1):', worst, '(must be >= 0)')
