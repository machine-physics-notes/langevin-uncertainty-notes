"""Rigorous upper bound of g0*D(g0), V = cos x.  Candidate from the floating-point solver, bound evaluated in Arb ball arithmetic.
For ANY p with level-0 residual zero:  D = <v,p> - <Rp,r> - <Re,r>,  r = v + L p,  |<Re,r>| <= <r,N^-1 r>/g.
Symmetrised basis u = f e^{-V/2}: L~ = a+ (d_x+V'/2) + a (d_x-V'/2) - g N, V' = -sin x; norms are plain l2 sums."""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/../note008')
import numpy as np
from flint import arb, acb, ctx
ctx.prec=100
def bound(gnum,gden,M,K):
    from k4 import K4
    S=K4(M,K); g=gnum/gden; D,l4,bad=S.solve([(1.,0.)],g); ph=S.phi.reshape(K,-1)      # float candidate
    sg=np.sign((S.Om[:S.nk]).real[M]); ph=ph*sg
    G=arb(gnum)/gden; half=arb(1)/2; I0=arb(1).bessel_i(arb(0)); nk=2*M+3; off=M+1
    Ik=[half.bessel_i(arb(abs(k))) for k in range(-off,off+1)]
    c=float(np.vdot([float(x.mid()) for x in Ik[1:-1]],ph[1]).real/sum(float(x.mid())**2 for x in Ik[1:-1]))
    z=acb(0)
    p=[[z]+[acb(arb(float(a.real)),arb(float(a.imag))) for a in ph[n]]+[z] for n in range(K)]
    p[1]=[acb(arb(c)*b) for b in Ik]                                                 # exactly c e^{V/2}, tail |k|>M+1 handled below
    Om=[acb(b*(-1)**(k%2))/I0.sqrt() for k,b in zip(range(-off,off+1),Ik)]
    def sx(u): # -sin x * u : coefficient at k = -(u_{k-1}-u_{k+1})/(2i)
        return [ ( (u[j+1] if j+1<nk else z) - (u[j-1] if j>0 else z) )/acb(0,2) for j in range(nk)]
    def dx(u): return [u[j]*acb(0,j-off) for j in range(nk)]
    up=[];dn=[]
    for u in p:
        s=sx(u);d=dx(u); up.append([a+b/2 for a,b in zip(d,s)]); dn.append([a-b/2 for a,b in zip(d,s)])
    def nz(u): return u if u else [z]*nk
    tot=arb(0); Rpr=arb(0); vp=arb(0)
    for n in range(1,K+1):
        r=[z]*nk
        r=[a+b*arb(n).sqrt() for a,b in zip(r,up[n-1])]
        if n+1<K: r=[a+b*arb(n+1).sqrt() for a,b in zip(r,dn[n+1])]
        if n<K: r=[a-b*G*n for a,b in zip(r,p[n])]
        if n==1: r=[a+b for a,b in zip(r,Om)]; vp=sum(((a.conjugate()*b).real for a,b in zip(Om,p[1])),arb(0))
        tot+=sum((a.real**2+a.imag**2 for a in r),arb(0))/n
        if n<K: Rpr+=(-1)**n*sum(((a.conjugate()*b).real for a,b in zip(p[n],r)),arb(0))
    # level 0: residual (A p)_0 = (d_x - V'/2) c e^{V/2} = 0 exactly
    # neglected Fourier tails of p_1, Omega: I_k(1/2) <= (1/4)^k e^{1/16}/k!, k > M >= 20: below 1e-29 each; all other factors < 1e6
    tail=arb(0,1e-15)
    D_=vp-Rpr; hi=G*(D_+tot/G)+tail; lo=G*(D_-tot/G)+tail
    return D*g,lo,hi,tot
if __name__=='__main__':
    for a in ((1,20,32,320),(1,10,24,160)):
        f,lo,hi,tot=bound(*a); print('g0 = %d/%d'%a[:2],'float gD %.9f'%f,'rigorous  gD in [',lo.str(12),',',hi.str(12),'] residual^2',tot.str(5))
