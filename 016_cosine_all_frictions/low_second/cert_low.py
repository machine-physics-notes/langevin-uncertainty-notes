"""Rigorous (Arb) evaluation of the lower bound of g^3 l4 for all 0 < g <= g0, V = cos x.  See REPORT.md, Proof.  usage: cert_low.py"""
import time
from flint import arb, acb, ctx
ctx.prec = 80
PI = arb.pi(); I0 = arb(1).bessel_i(arb(0)); I1 = arb(1).bessel_i(arb(1)); Zf = 2*PI*I0*(2*PI).sqrt()


def Q(a, b=1): return arb(a)/b
def hull(a, b): return a.union(b)
def ellE(m): return acb(m).elliptic_e().real
def ellK(m): return acb(m).elliptic_k().real
def J(E): return 4*(2*(E+1)).sqrt()*ellE(2/(E+1))                    # int_0^{2pi} sqrt(2(E-cos x)) dx, E>1
def Jt(E): m = (E+1)/2; return 16*(ellE(m)-(1-m)*ellK(m))            # action of the closed orbit, E<1


# trial function w (w(1)=s0), W = e^E int_E^inf w e^-E' dE', w = W-W'
c1, c2, c3, B, C, lam, s0 = Q(27, 100), Q(9, 100), Q(25, 1000), Q(65, 100), Q(72, 100), Q(1, 2), Q(-9, 100)
ak, bk = Q(1125, 10000), Q(466, 1000)                                # comparison function a_k + b_k(E)|v|, b_k = bk*t/(t+2)^{3/2}, t=E-1


def run(E):
    t = E-1; e = C*(-lam*t).exp()
    return s0-C+B*t+e, B-lam*e, s0-C+B*(t+1)+e/(1+lam)


W1 = s0-C+B+C/(1+lam)


def trap(E):
    q = E-1; w = s0+c1*q+c2*q*q+c3*q**3; wp = c1+2*c2*q+3*c3*q*q; P = w+wp+2*c2+6*c3*q+6*c3; P1 = s0+c1+2*c2+6*c3
    return w, wp, P+(W1-P1)*q.exp()


def integrals(Nr=6000, Nt=3000, Tmax=40):
    S = dict.fromkeys(('Lam', 'F2', 'wF', 'mean', 'en', 'd1', 'rho'), arb(0))
    # ---- running region, both signs of velocity: factor 2/Zf
    t0 = arb(0); J0 = arb(8); Flo = Fhi = arb(0); M3 = Q(64, 3)
    for i in range(1, Nr+1):
        t1 = Q(Tmax)*Q(i, Nr)**3; J1 = J(1+t1); dt = t1-t0; E = 1+hull(t0, t1); eE = (-E).exp()
        Jc = hull(J0, J1); dJ = J1-J0                                # J increasing in E; int T dE over the cell = dJ
        inv = hull(1/J1, 1/J0)*dt; F0 = Flo
        Flo = arb((Flo+2*PI*dt/J1).lower()); Fhi = arb((Fhi+2*PI*dt/J0).upper()); F = hull(F0, Fhi)
        w, wp, W = run(E)
        S['Lam'] += eE*inv; S['F2'] += F*F*eE*dJ; S['wF'] += W*eE*inv; S['mean'] += w*eE*dJ; S['en'] += wp*wp*eE*Jc*dt
        S['d1'] += W*W*eE*(dJ-4*PI**2*inv)
        t = E-1; s = (t+2).sqrt(); b = bk*t/s**3; bp = bk/s**3-Q(3, 2)*bk*t/s**5
        p0, p1, p2 = F+b, -ak, -(b-bp); M3n = M3+3*Jc*dt; M3c = hull(M3, M3n); M3 = M3n
        S['rho'] += eE*(p0*p0*dJ+(4*PI*p0*p1+(p1*p1+2*p0*p2)*Jc+8*PI*E*p1*p2+p2*p2*M3c)*dt)
        t0, J0 = t1, J1
    # tail E > 41: F <= pi t/4, |w|,|w'|,|W| <= 1+t, J <= 2 pi sqrt(2(E+1)), T <= 1, M3 <= 2 pi (2(E+1))^{3/2}: each integrand is below 1e4 E^4 e^-E, total < 1e-7
    for k in S: S[k] += arb(0, 1e-7)
    R = {k: 2*val/Zf for k, val in S.items()}; R['Lam'] = 8*PI**2/Zf*S['Lam']; R['wF'] = 8*PI**2/Zf*S['wF']
    # ---- trapped region, factor 1/Zf ; int T_t dE = d J_t ; J_t increasing, J_t(-1)=0, J_t(1)=16
    S = {'mean': arb(0), 'en': arb(0), 'd1': arb(0), 'v2': arb(0)}; J0 = arb(16); q0 = arb(0)
    for i in range(1, Nt+1):
        q1 = 2*Q(i, Nt)**2; J1 = Jt(1-q1) if i < Nt else arb(0); dJ = J0-J1; E = 1-hull(q0, q1); eE = (-E).exp()
        Jc = hull(J0, J1); w, wp, W = trap(E); dt = q1-q0
        S['mean'] += w*eE*dJ; S['en'] += wp*wp*eE*Jc*dt; S['d1'] += W*W*eE*dJ; S['v2'] += eE*Jc*dt; q0, J0 = q1, J1
    for k in ('mean', 'en', 'd1'): R[k] += S[k]/Zf
    R['rho'] += ak**2*S['v2']/Zf
    return R


def uh2(gD, N=4000):                                                 # ||u_h||^2 in the probability e^{-cos x} dx/(pi I0) on (0,pi)
    H = PI*(gD*I0**2-1); u = arb(0); tot = arb(0)
    for i in range(N):
        x = hull(PI*i/N, PI*(i+1)/N); f = gD*I0*x.cos().exp()-1-H*x.sin()**2*x.cos().exp()/(PI*I1); un = u+f*PI/N
        uc = u+f*hull(arb(0), PI/N); tot += uc**2*(-x.cos()).exp()*PI/N; u = un
    return tot/(PI*I0)


def final(R, gnum, gden, gDhi, n=2000):
    g = Q(gnum, gden); L = R['Lam']; eta0 = arb((gDhi-L).upper()); d1, d2 = R['d1'].sqrt(), R['rho'].sqrt()
    a, b = uh2(L).upper(), uh2(gDhi).upper(); U2 = a if bool(a > b) else b      # u_h is affine in gD, its norm convex: endpoints suffice
    tau = Q(4, 10); kap2 = 1/Q(324, 100); t3, t5 = Q(61, 100), Q(32, 100)
    CC = [(1+t3)/2+kap2*(1+tau)-L/2, (1+1/t3)/3+(1+t5)/4-L/4, (1+1/t5)/5+Q(2, 6), Q(2, 7)+Q(2, 8)]
    Cc = Q(118, 100); assert all(bool(z <= Cc) for z in CC), CC
    e0 = (1+1/tau)*g*g*arb(U2); lo = None
    for i in range(n):
        eta = hull(eta0*i/n, eta0*(i+1)/n); gD = L+eta; d = d1+gD*d2
        val = 2*R['wF']-R['en']-2*gD*R['mean']-gD*R['F2']-2*gD*ak*eta-Cc*eta-d*d/(Cc-gD)-e0
        low = val.lower(); lo = low if lo is None or bool(low < lo) else lo
    return lo, eta0, U2, e0


if __name__ == '__main__':
    t = time.time(); R = integrals()
    for k, val in R.items(): print('%5s' % k, val.str(8))
    print('d1', R['d1'].sqrt().str(8), 'd2', R['rho'].sqrt().str(8), '%.0fs' % (time.time()-t))
    for a, h in (((1, 80), Q(15841, 100000)), ((1, 20), Q(191366, 1000000)), ((1, 10), Q(221412, 1000000))):
        lo, eta0, U2, e0 = final(R, *a, h)
        print('g0 = %d/%d, using gD(g0) <= %s: g^3 l4 >= %s for all 0<g<=g0' % (*a, h.str(8), lo.str(8)), ' eta0', eta0.str(6), 'U2', U2.str(6), 'e0', e0.str(5), flush=True)
