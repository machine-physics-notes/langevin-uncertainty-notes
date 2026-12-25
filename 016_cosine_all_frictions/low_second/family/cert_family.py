"""Rigorous (Arb) bound g^3 l4 >= m > 0 for all 0 < g <= g0 and all A in a cell, V = A cos x, given gD(g0;A) <= U on the cell.  See REPORT.md.
usage: cert_family.py nproc out.jsonl     (parameters: floating optimiser fd2.py at the cell centre, rounded; they need no error control)"""
import sys, json, time
from flint import arb, acb, ctx
ctx.prec = 80
PI = arb.pi()
def Q(a, b=1): return arb(a)/b
def hull(a, b): return a.union(b)
def dec(z): return arb(repr(float(z)))
def J1(e): return 4*(2*(e+1)).sqrt()*acb(2/(e+1)).elliptic_e().real                    # A = 1, e = E/A > 1
def Jt1(e): m = (e+1)/2; return 16*(acb(m).elliptic_e().real-(1-m)*acb(m).elliptic_k().real)
NR, NT, EM = 6000, 3000, 80
def tables():
    R = []; e0 = arb(1); j0 = arb(8); Fl = Fh = arb(0); M3 = Q(64, 3)
    for i in range(1, NR+1):
        e1 = 1+EM*Q(i, NR)**3; j1 = J1(e1); de = e1-e0; Jc = hull(j0, j1); inv = hull(1/j1, 1/j0)*de; F0 = Fl
        Fl = arb((Fl+2*PI*de/j1).lower()); Fh = arb((Fh+2*PI*de/j0).upper()); M3n = M3+3*Jc*de
        R.append((hull(e0, e1), de, j1-j0, Jc*de, inv, hull(F0, Fh), hull(M3, M3n)*de)); e0, j0, M3 = e1, j1, M3n
    T = []; q0 = arb(0); j0 = arb(16)
    for i in range(1, NT+1):
        q1 = 2*Q(i, NT)**2; j1 = Jt1(1-q1) if i < NT else arb(0); T.append((1-hull(q0, q1), j0-j1, hull(j0, j1)*(q1-q0))); q0, j0 = q1, j1
    return R, T
TAB = None
def integrals(A, p):
    global TAB
    if TAB is None: TAB = tables()
    c1, c2, c3, B, C, lam, s0, ak, bk, ck = p; ra = A.sqrt(); a15 = A*ra; I0 = A.bessel_i(arb(0)); Zf = 2*PI*I0*(2*PI).sqrt()
    S = dict.fromkeys(('Lam', 'F2', 'wF', 'mean', 'en', 'd1', 'rho'), arb(0)); W1 = s0-C+B+C/(1+lam)
    for e, de, dj, jde, inv, F1, m3 in TAB[0]:
        t = A*(e-1); t = hull(arb(0), t) if not bool(t >= 0) else t; eE = (-A*e).exp(); x = C*(-lam*t).exp(); w = s0-C+B*t+x; wp = B-lam*x; W = s0-C+B*(t+1)+x/(1+lam); F = ra*F1
        S['Lam'] += eE*inv; S['F2'] += F*F*eE*dj; S['wF'] += W*eE*inv; S['mean'] += w*eE*dj; S['en'] += wp*wp*eE*jde; S['d1'] += W*W*eE*(dj-4*PI**2*inv)
        r = (t+ck).sqrt(); b = bk*t/r**3; p2 = bk/r**3-Q(3, 2)*bk*t/r**5-b; p0 = F+b
        S['rho'] += eE*(p0*p0*ra*dj+(4*PI*p0*(-ak)+8*PI*A*e*(-ak)*p2)*A*de+(ak*ak+2*p0*p2)*a15*jde+p2*p2*a15*A*m3)
    # tail e > 81, A >= 1/2: E >= 40.5; integrands below 1e4 E^4 e^-E (as in ../cert_low.py), total < 1e-7
    f = {'Lam': 8*PI**2*ra, 'F2': 2*ra, 'wF': 8*PI**2*ra, 'mean': 2*ra, 'en': 2*a15, 'd1': 2*ra, 'rho': arb(2)}
    X = {k: (f[k]*z+arb(0, 1e-6))/Zf for k, z in S.items()}
    P1 = s0+c1+2*c2+6*c3; S = {'mean': arb(0), 'en': arb(0), 'd1': arb(0), 'v2': arb(0)}
    for e, dj, jde in TAB[1]:
        q = A*(e-1); eE = (-A*e).exp(); w = s0+c1*q+c2*q*q+c3*q**3; wp = c1+2*c2*q+3*c3*q*q; W = w+wp+2*c2+6*c3*q+6*c3+(W1-P1)*q.exp()
        S['mean'] += w*eE*dj; S['en'] += wp*wp*eE*jde; S['d1'] += W*W*eE*dj; S['v2'] += eE*jde
    X['mean'] += ra*S['mean']/Zf; X['en'] += a15*S['en']/Zf; X['d1'] += ra*S['d1']/Zf; X['rho'] += ak*ak*a15*S['v2']/Zf
    return X
def level1(A, c, N=1500):
    """K(x) = int_0^x (I0 - e^{-V}), P = int_0^x K + c; averages with 1/Z over the circle"""
    I0 = A.bessel_i(arb(0)); Z = 2*PI*I0; K = arb(0); P = c; dx = PI/N; k1 = Ph1 = Ph0 = KK = arb(0)
    for i in range(N):
        x = hull(PI*i/N, PI*(i+1)/N); cs = x.cos(); f = I0-(-A*cs).exp(); Kc = K+f*hull(arb(0), dx); Pc = P+Kc*hull(arb(0), dx); eV = (A*cs).exp()
        k1 += (Pc*x.sin()*A)**2*eV*dx; Ph1 += Pc*eV*dx; Ph0 += Pc*dx; KK += eV*Kc*Kc*dx; K += f*dx; P += Kc*dx
    return (2*k1/Z).sqrt(), 2*I0*Ph1/Z, 2*Ph0/Z, 2*KK/Z
def certify(Alo, Ahi, g0, U, p, c, th, t3, t5, n=300):
    A = hull(dec(Alo), dec(Ahi)); p = [dec(z) for z in p]; g = dec(g0); U = dec(U); X = integrals(A, p); L = X['Lam']; L = hull(arb(L.lower()), arb(L.upper()))
    d1, d2 = arb(X['d1'].upper()).sqrt(), arb(X['rho'].upper()).sqrt(); k1, Ph1, Ph0, KK = level1(A, dec(c)); t3, t5, th = dec(t3), dec(t5), dec(th)
    CC = [(1+t3)/2-L/2, (1+1/t3)/3+(1+t5)/4-L/4, (1+1/t5)/5+Q(1, 3)-L/6, Q(2, 7)+Q(1, 4)]; C = arb(max(float(z.upper()) for z in CC)*(1+1e-12)); assert all(bool(z <= C) for z in CC)
    eta0 = arb((U-L).upper()); lo = None
    for i in range(n):
        eta = hull(eta0*i/n, eta0*(i+1)/n); gD = L+eta; d = d1+gD*d2; k = C+th-gD; assert bool(k > 0)
        m2 = (g*gD*k1)**2/th; e1 = 2*(gD*Ph1-Ph0)-gD*KK; e1 = arb(max(0., float(e1.upper()))*(1+1e-12))           # its negative part is dropped (g may be small)
        sq = eta0*(i+1)/n; sq = sq.sqrt(); st = d/k
        loss = 2*d*sq-k*eta*(i > 0) if bool(st > sq) else d*d/k                                                  # max over 0 <= s <= sqrt(eta) of 2 d s - k s^2
        if i == 0 and bool(st > sq): loss = 2*d*sq
        val = 2*X['wF']-X['en']-2*gD*X['mean']-gD*X['F2']-2*gD*p[7]*eta-(C+th)*eta-loss-m2-g*g*gD*e1; low = float(val.lower()); lo = low if lo is None or low < lo else lo
    return lo, {k: z.str(5) for k, z in X.items()}
def cell(a):
    Alo, Ahi, g0, slack, depth = a
    from fd2 import design2, gDf, Fam
    Am = (Alo+Ahi)/2; gD = gDf(Alo, g0)[0]; U = round(gD+slack+5e-6, 5); s, b, k = design2(Am, g0, U-Fam(Am).Lam); p = [round(float(z), 5) for z in b[1]]
    try: lo, X = certify(Alo, Ahi, g0, U, p, round(k['c'], 5), b[2], round(b[3][1], 3), round(b[3][2], 3))
    except (AssertionError, ValueError) as ex: lo, X = -9., repr(ex)
    return dict(Alo=Alo, Ahi=Ahi, g0=g0, U=U, gD_float_at_Alo=gD, lower=lo, design=float(b[0]), Lam4=s.Lam4, p=p, c=round(k['c'], 5), th=b[2], t3=round(b[3][1], 3), t5=round(b[3][2], 3), depth=depth, X=X)
def g0of(A): return .1 if A < 1.3 else (.05 if A < 1.7 else .025)
if __name__ == '__main__':
    if sys.argv[1] == 'test':
        t = time.time(); r = cell((1., 1., .1, 1e-4, 0)); print(r, time.time()-t); t = time.time(); r = cell((1., 1.02, .1, 1e-3, 0)); print(r['lower'], r['design'], time.time()-t); r = cell((1.98, 2., .025, 5e-4, 0)); print(r['lower'], r['design'], r['X']); sys.exit()
    from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
    ed = [round(.5+.05*i, 5) for i in range(31)]; ok = bad = 0
    with ProcessPoolExecutor(int(sys.argv[1])) as ex, open(sys.argv[2], 'w') as fh:
        sl = lambda A: .002 if A < 1.3 else 5e-4
        todo = {ex.submit(cell, (a, b, g0of(a), sl(a), 0)) for a, b in zip(ed[:-1], ed[1:])}
        while todo:
            done, todo = wait(todo, return_when=FIRST_COMPLETED)
            for f in done:
                r = f.result(); print(r['Alo'], r['Ahi'], r['g0'], 'U', r['U'], 'lower %.5f design %.5f'%(r['lower'], r['design']), flush=True)
                if r['lower'] > .02*r['Lam4']: ok += 1; fh.write(json.dumps(r)+'\n'); fh.flush()
                elif r['depth'] < 5: m = round((r['Alo']+r['Ahi'])/2, 7); todo |= {ex.submit(cell, (x, y, r['g0'], sl(x), r['depth']+1)) for x, y in ((r['Alo'], m), (m, r['Ahi']))}
                else: bad += 1; fh.write(json.dumps(dict(r, FAILED=True))+'\n')
    print('certified cells', ok, 'failed', bad)
