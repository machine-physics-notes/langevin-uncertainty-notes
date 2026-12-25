"""Referee 4: every term of (F) at one A inside a cell, own quadrature in (x, velocity) and (x, E); vcell only for the comparison column. usage ownF.py file index frac"""
import sys, json, os, math, numpy as np
from numpy.polynomial import hermite_e as He
from scipy.special import iv
H0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H0, '..', 'low1', 'family'))
def setup():
    # y = s^2 = E - A, x in [0,pi] graded to 0; dmu for E > A, both signs of the velocity: (2/Z) e^{-A-y} dy dx / vel
    t, w = np.polynomial.legendre.leggauss(24)
    ed = np.concatenate([[0], np.geomspace(1e-9, 1, 28), np.arange(1.3, 7.6, .3)]); s = np.concatenate([(b-a)/2*t+(a+b)/2 for a, b in zip(ed, ed[1:])]); ws = np.concatenate([(b-a)/2*w for a, b in zip(ed, ed[1:])])
    ex = np.concatenate([[0], np.geomspace(1e-10, 1, 30)*np.pi]); x = np.concatenate([(b-a)/2*t+(a+b)/2 for a, b in zip(ex, ex[1:])]); wx = np.concatenate([(b-a)/2*w for a, b in zip(ex, ex[1:])])*2
    return s, ws, x, wx
def herm(n, y): c = np.zeros(n+1); c[n] = 1/math.sqrt(math.factorial(n)); return He.hermeval(y, c)
def F(C, A, g1=None):
    g1 = g1 or C['g1']; I0 = iv(0, A); Z = math.sqrt(2*np.pi)*2*np.pi*I0; b = C['b']; M = C['M']; ne = C['K']//2
    X = 2*np.pi*(np.arange(128)+.5)/128; vg, wg = np.polynomial.hermite_e.hermegauss(60); wg = wg/wg.sum(); wx = np.exp(-A*np.cos(X)); wx /= wx.sum(); mu = wx[:, None]*wg; av = lambda f: (f*mu).sum()
    E = vg**2/2+A*np.cos(X)[:, None]; HH = np.array([herm(n, vg) for n in range(2*ne+3)]); dH = np.array([0*vg]+[math.sqrt(n)*HH[n-1] for n in range(1, 2*ne+3)])
    ks = np.arange(1, M+1); Sx = np.sin(np.outer(X, ks)); Cx = np.cos(np.outer(X, ks))*ks; lv = 2*np.arange(ne)
    def Ae(e): e = np.array(e); return vg*(Cx@e.T@HH[lv])+A*np.sin(X)[:, None]*(Sx@e.T@dH[lv])
    def De2(e): e = np.array(e); return av((Sx@e.T@dH[lv])**2)
    lev = lambda q: np.array([(q*HH[n]*wg).sum(1) for n in range(2*ne+3)])      # Hermite coefficients as functions of x
    chi = C['a1']*E+C['a2']*E*E; He3 = vg**3-3*vg; He5 = vg**5-10*vg**3+15*vg; P3 = (C['ga'][0]+C['ga'][1]*np.cos(X)[:, None])*He3+C['ga'][2]*He5
    q1 = lev(vg+Ae(C['e1'])/g1); L = sum((q1[n]**2*wx).sum()/n for n in range(1, 2*ne+3, 2))+De2(C['e1']); assert abs(q1[0::2]).max() < 1e-10
    Q = vg*chi-C['S']*vg-C['Ls']*P3; q = lev(Q+Ae(C['e'])/g1); u2 = sum((q[n]**2*wx).sum()/n for n in range(1, 2*ne+3, 2)); De = De2(C['e'])
    p3 = lev(P3); Pn = av(P3**2); Ps = sum((p3[n]**2*wx).sum()/n for n in range(1, 2*ne+3)); chib = av(chi); Dch = av((vg*(C['a1']+2*C['a2']*E))**2)
    s, ws, x, wq = setup(); vel = np.sqrt(2*(s[:, None]**2+2*A*np.sin(x/2)**2)); dm = (2/Z)*(ws*2*s*np.exp(-A-s*s))[:, None]*wq/vel; Es = A+s*s; I = lambda f: (f*dm).sum()
    qq = np.sqrt(2*(Es-b*A)); q0 = math.sqrt(2*A*(1-b)); f1 = C['c']*(qq-q0); f2 = qq**3-q0**3; d1 = C['c']/qq; d2 = 3*qq      # H_i = f_i(E) sign(vel), dH_i/dvel = vel f_i'(E)
    f1, f2, d1, d2 = [z[:, None] for z in (f1, f2, d1, d2)]; vp = I(f1*vel); vH = [vp, I(f2*vel)]; N = [I(vel*vel*d1*d1), I(vel*vel*d1*d2), I(vel*vel*d2*d2)]; p2 = I(f1**2+0*vel); l = 2*vp-N[0]; ep = [vp-N[0], vH[1]-N[1]]
    cx = np.cos(x); P3s = (C['ga'][0]+C['ga'][1]*cx)*(vel**3-3*vel)+C['ga'][2]*(vel**5-10*vel**3+15*vel); pp = p2-vp**2*I0**2; r2 = pp-2*I(f1*P3s)+Pn
    dHs = C['eta1']*vel*d1+C['eta2']*vel*d2; Kc = np.arange(0, M+4); uDH = 0; cc = np.cos(np.outer(Kc, x)); cX = np.cos(np.outer(X, Kc))
    for n in range(1, 2*ne+3, 2):                      # u = sum q_n/sqrt(n) h_{n-1}; <u, DH> by a two-dimensional integral over E > A
        a = np.array([(q[n]*cX[:, j]).mean()*(2 if j else 1) for j in Kc])/math.sqrt(n); uDH += I(herm(n-1, vel)*(a@cc)*dHs)
    u2H = u2-2*uDH+I(dHs**2)
    n = 256; xx = 2*np.pi*np.arange(n)/n; w = np.exp(-A*np.cos(xx))/(2*np.pi*I0); kk = np.fft.fftfreq(n, 1/n); W = np.fft.ifft(np.where(kk != 0, np.fft.fft(2*np.pi*w-1)/np.where(kk != 0, kk**2, 1), 0)).real
    om = I0*np.exp(A*np.cos(xx))*(W+C['chat']); nu2 = (A*A*np.sin(xx)**2*om**2*w).sum()*2*np.pi/n
    Lb, Ls, be, b2 = C['Lb'], C['Ls'], C['beta'], C['beta2']; S = C['S']-chib; xi = Lb-l; th = Ls-l; Xg = np.linspace(0, math.sqrt(xi), 200001); c3 = 2*math.sqrt(Ps)*(abs(Xg**2-th)*Xg).max()
    k0 = (Lb**2+Lb*l+l*l)*I0**2+pp+r2/be; co = 2*S-k0-Lb*(1+be)/3; ce = 2*S-k0-1-b2
    main = 2*I(f1*vel*(C['a1']*Es[:, None]+C['a2']*Es[:, None]**2-chib)); val = main-Dch+2*S*ep[0]+2*(C['eta1']*ep[0]+C['eta2']*ep[1])-c3-l*(l*l*I0**2+pp+r2/be)-(g1*Lb)**2*nu2/b2-u2H/co-De/ce
    return dict(val=val, L=L, u2=u2, u2H=u2H, De=De, p2=p2, vp=vp, l=l, pp=pp, r2=r2, c3=c3, co=co, ce=ce, s=S, nom2=nu2, N00=N[0], N01=N[1], N11=N[2], ep0=ep[0], ep1=ep[1], Dch=Dch)
if __name__ == '__main__':
    from vcell import cell; from solver import solve
    f, i, fr = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]); L = [json.loads(z) for z in open(os.path.join(H0, '..', 'low1', 'family', f)) if z.endswith('\n')]
    if i < 0: i = min(range(len(L)), key=lambda j: L[j]['bound'])
    C = L[i]; A = C['lo']+fr*(C['hi']-C['lo']); own = F(C, A); r = cell(C, A, A, C['g1'], True); r['ep0'], r['ep1'] = r['ep']
    print(f, i, 'cell [%.5f, %.5f] A=%.6f g1=%g stored bound %.6f' % (C['lo'], C['hi'], A, C['g1'], C['bound'])); mx = 0; out = []
    for k, z in own.items(): c = float(r[k].mid()); mx = max(mx, abs(z-c)); out.append('%s %.8f (%.0e)' % (k, z, z-c))
    print('  own value (difference from vcell):', ', '.join(out)); print('  largest difference %.1e' % mx, '  Lbar %.6f' % C['Lb'])
    M, N = (30, 700) if A < 2 else (34, 900)
    for g in (C['g1'], C['g1']*.4): t = solve(A, g, M, int(N*(C['g1']/g)**.5)); print('  g=%.3f true g3l4 %.7f  gD %.7f (<= Lbar %s)  stored bound/true %.4f' % (g, t[1], t[0], t[0] <= C['Lb'], C['bound']/t[1]), flush=True)
