"""Rigorous upper bound of g0*D(g0;A) for all A in [Ac-al, Ac+al], V = A cos x: the residual bound of ../certD.py with every vector a polynomial in delta = A - Ac.
p (symmetrised, levels n != 1) is a fixed float vector; p_1 = c e^{-V/2}^{-1} = c e^{A cos x/2} and Omega = e^{-A cos x/2} (norm factor sqrt(I0(A)) kept separate) follow A exactly:
e^{+-delta cos x/2} = sum_{j<=JD} (+-delta cos x/2)^j/j! + remainder, |remainder| <= (|delta|/2)^{JD+1}.
usage: certD_family.py nproc cells.jsonl out.jsonl"""
import sys, json; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/../../note008')
import numpy as np
from flint import arb, acb, arb_poly, acb_poly, ctx
ctx.prec = 100
JD = 4
def dec(z): return arb(repr(float(z)))
def poly(Ac, g0, M, K):
    """returns arb_polys in delta: vp (<v,p> sqrt(I0) factor removed), Rpr, tot, split by powers of the normalisation: r = q + Om_hat/sqrt(I0)"""
    from k4 import K4
    S = K4(M, K); D, l4, bad = S.solve([(Ac, 0.)], g0); ph = S.phi.reshape(K, -1); ph = ph*np.sign(S.Om[M].real)
    G = dec(g0); A = dec(Ac); half = arb(1)/2; EX = JD+2; off = M+EX; nk = 2*off+1; ks = range(-off, off+1); z = acb_poly([0])
    I0f = float(A.bessel_i(arb(0)).mid()); ph = ph*np.sqrt(I0f)                        # now source is Om_hat = e^{-A cos/2} (unnormalised): p scaled by sqrt(I0(Ac))
    def expo(sg):                                                                    # coefficients of e^{sg A cos x/2} as polynomials in delta
        base = [(A/2).bessel_i(arb(abs(k)))*(1 if sg > 0 or k % 2 == 0 else -1) for k in range(-off-JD, off+JD+1)]; lay = [base]; cur = base
        for j in range(1, JD+1):
            n = len(cur); cur = [((cur[i-1] if i else arb(0))+(cur[i+1] if i+1 < n else arb(0)))*sg/arb(4*j) for i in range(n)]; lay.append(cur)
        return [acb_poly([acb(l[i+JD]) for l in lay]) for i in range(nk)]
    Ep, Em = expo(1), expo(-1)
    e0 = [float((A/2).bessel_i(arb(abs(k))).mid()) for k in range(-M, M+1)]; c = float(np.dot(e0, ph[1].real)/np.dot(e0, e0))
    p = [[z]*EX+[acb_poly([acb(arb(float(a.real)), arb(float(a.imag)))]) for a in ph[n]]+[z]*EX for n in range(K)]; p[1] = [q*acb(arb(c)) for q in Ep]
    AP = acb_poly([acb(A), acb(1)]); i2 = acb(0, 1)/2
    def ops(u):                                                                      # (d_x + V'/2)u, (d_x - V'/2)u ; V'/2 = -(A/2) sin x ; -sin x u : (u_{k+1}-u_{k-1})/(2i)
        s = [((u[j+1] if j+1 < nk else z)-(u[j-1] if j else z))*(1/acb(0, 4)) for j in range(nk)]
        s = [q*AP if q.degree() >= 0 else q for q in s]; d = [u[j]*acb(0, j-off) for j in range(nk)]; return [a+b for a, b in zip(d, s)], [a-b for a, b in zip(d, s)]
    pr = [ops(u) for u in p]
    # d_x e^{V-type}: for level 1 (d_x - V'/2) p_1 = 0 and (d_x + V'/2) p_1 = V' p_1 hold exactly; the truncated polynomials satisfy them up to the remainder (added below)
    def sq(q): cs = q.coeffs(); re = arb_poly([a.real for a in cs]); im = arb_poly([a.imag for a in cs]); return re*re+im*im
    def ip(a, b): ca, cb = a.coeffs(), b.coeffs(); return arb_poly([x.real for x in ca])*arb_poly([x.real for x in cb])+arb_poly([x.imag for x in ca])*arb_poly([x.imag for x in cb])
    zero = arb_poly([0]); tot = zero; Rpr = zero; vp = zero
    for n in range(1, K+1):
        s = acb(arb(n).sqrt()); r = [a*s for a in pr[n-1][0]]
        if n+1 < K: s = acb(arb(n+1).sqrt()); r = [a+b*s for a, b in zip(r, pr[n+1][1])]
        if n < K: r = [a-b*acb(G*n) for a, b in zip(r, p[n])]
        if n == 1: r = [a+b for a, b in zip(r, Em)]; vp = sum((ip(a, b) for a, b in zip(Em, p[1])), zero)
        tot += sum((sq(a) for a in r), zero)*(arb(1)/n)
        if n < K: Rpr += sum((ip(a, b) for a, b in zip(p[n], r)), zero)*((-1)**n)
    return D*g0, vp, Rpr, tot, G
def ev(P, d): v = arb(0); [v := v*d+c for c in reversed(P.coeffs())]; return v
def upper(pp, Ac, lo, hi):
    """upper bound of g D on A in [lo,hi].  All vectors belong to the source e^{-V/2} = sqrt(I0(A)) Omega, so D = (...)/I0(A)."""
    f, vp, Rpr, tot, G = pp; best = None; n = 8
    for i in range(n):
        a = dec(lo)+(dec(hi)-dec(lo))*i/n; b = dec(lo)+(dec(hi)-dec(lo))*(i+1)/n; A = a.union(b); d = A-dec(Ac)
        rem = float(abs(d).upper()/2)**(JD+1)*1e5+1e-15                             # remainder of both exponentials, times a generous bound of all co-factors (norms of p, r, G^-1: below 1e4)
        v = (G*(ev(vp, d)-ev(Rpr, d))+ev(tot, d))/A.bessel_i(arb(0))+arb(0, rem); u = float(v.upper()); best = u if best is None or u > best else best
    return best*(1+1e-14)
def grid(g0): return (24, 160) if g0 >= .09 else ((32, 340) if g0 >= .045 else (44, 620))
def job(a):
    Ac, al, g0 = a; pp = poly(Ac, g0, *grid(g0)); return Ac, al, g0, pp[0], [upper(pp, Ac, Ac-al+2*al*i/16, Ac-al+2*al*(i+1)/16) for i in range(16)]
if __name__ == '__main__':
    import time
    for a in ((1., .02, .1), (1.5, .01, .05), (2., .01, .025)):
        t = time.time(); r = job(a); print(a, 'float centre %.7f'%r[3], [round(z, 6) for z in r[4]], 'float at left edge', end=' ')
        from fd2 import gDf; print('%.7f'%gDf(a[0]-a[1], a[2])[0], '%.0fs'%(time.time()-t), flush=True)
