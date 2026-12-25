"""Referee 3: every identity and inequality behind Theorem G with the true phi1, phi2, general potentials."""
import sys,numpy as np
from sol import Pot,Sol
from red import Red,L
P={'A2':[(.35,.55),(.75,-.3)],'B2':[(.12,.2),(.3,-.1)],'three':[(.3,.2),(-.2,.35),(.6,.1)],'cos':[(1.,0)]}
def check(nm,g,nx,K,rng=np.random.default_rng(3)):
    p=Pot(P[nm]); r=Red(p); S=Sol(p,g,nx,K); D,l4=S.run(); gD=g*D; q4=g**3*l4; n=np.arange(K)
    f=S.p1*g/S.w0                                       # hatted phi, mu-normalised values of Hermite levels; row weight m_j = w0^2
    m=S.w0**2; nr=lambda a:(a*a*m).sum()
    e=f[::2]; z=np.sqrt(n[::2])[:,None]*e; y=nr(z); eta=gD-r.Lam
    # velocity grid per x, split at all separatrix speeds
    gx,gw=np.polynomial.legendre.leggauss(16); lev=sorted({r.U}|{h for _,h in r.inmax}); X=[];VV=[];W=[];J=[]
    for j,xj in enumerate(S.x):
        cut=[0.]+[np.sqrt(2*(h-S.U[j])) for h in lev if h>S.U[j]+1e-12]; c0=cut[-1]; pts=set(cut)
        for c in cut: pts|={c+s*d for d in (.01,.03,.08,.2,.4) for s in (1,-1) if 0<c+s*d}
        pts|=set(np.arange(c0+.7,8.75,.4)); pts=sorted(pts)
        for a,b in zip(pts[:-1],pts[1:]):
            if b-a<1e-13: continue
            vv=(a+b)/2+(b-a)/2*gx; VV.append(vv); W.append((b-a)/2*gw*m[j]*np.exp(-vv*vv/2)/np.sqrt(2*np.pi)*2); J.append(np.full(16,j))
    v=np.concatenate(VV); W=np.concatenate(W); J=np.concatenate(J); E=v*v/2+S.U[J]; x=S.x[J]     # weight 2 = both signs of velocity
    h0=np.ones_like(v); h1=v.copy(); o=np.zeros_like(v); ao=np.zeros_like(v); ee=np.zeros_like(v); ae=np.zeros_like(v); hm=h0; h=h1   # sums over levels
    ee+=f[0][J]
    sc=np.exp(-v*v/4); hm=h0*sc; h=h1*sc
    for k in range(1,K):                                  # h = h_k e^{-v^2/4}
        if k%2: o+=f[k][J]*h; ao+=np.sqrt(k)*f[k][J]*hm
        else: ee+=f[k][J]*h; ae+=np.sqrt(k)*f[k][J]*hm
        h,hm=(v*h-np.sqrt(k)*hm)/np.sqrt(k+1),h
    o/=sc; ao/=sc; ae/=sc; ee[:]=0
    I=lambda a:(a*W).sum(); run=E>r.U
    F=np.where(run,r.ev('F',x,E),0); JE=np.where(run,r.ev('J',x,E),1.); w=r.ev('w',x,E); wp=r.ev('wp',x,E); W0=r.ev('W',x,E)
    q=ao-np.where(run,v*L/JE,0); rr=o-F; s2=I(q*q); s=s2**.5
    print('== %s g %.4f nx %d K %d tail %.0e %.0e | gD %.6f Lam %.6f eta %.6f | g3l4 %.6f Lam4 %.6f <v phi2> %.0e'%(nm,g,nx,K,*S.tail,gD,r.Lam,eta,q4,r.Lam4,S.odd3))
    print('  S3: |q|^2+|ae|^2-eta %.1e  <1,q>-eta %.1e  shell'%(s2+y-eta,I(q)-eta),' '.join('%.0e'%I(q*np.where(run,v*b,0)) for b in (np.exp(-3*(E-r.U)),np.sin(5*E),(E<r.U+.3)*1.)),' |r| %.4f<=s %.4f'%(I(rr*rr)**.5,s))
    print('  S4: <w0 v,r> %.6f <W0,q> %.6f  |.|<= dW s %.6f ; <v w0,|..> <w0> %.0e |v w0p|^2 %.6f vs %.6f; |o|^2 %.5f<=%.5f'%(I(w*v*rr),I(W0*q),r.dW*s,I(w),I(v*v*wp*wp),r.dir,I(o*o),r.F2+2*r.F2**.5*s+s2))
    u=e[0]+np.sqrt(2)*e[1]; z2=nr(z[1])**.5; row=[nr(z[i]/np.sqrt(n[2*i])+z[i+1]/np.sqrt(n[2*i]+1)) for i in range(1,len(z)-1)]; ve=nr(u)+sum(row)
    hh=gD*r.Z*np.exp(S.U)/L-1; up=g*hh+p.d(S.x)*z[1]
    print('  S5: |u|^2 %.6f <= E3 %.6f ; <u>-<z2> %.0e ; flux o1 %.0e; int|h| %.3f<=%.3f; osc/2 %.4f<= int|up|/4 %.4f ; rows3+ %.6f<=%.6f'%(nr(u),(1+2*r.kap2)*z2**2+g*g*L*L/2,(u*m).sum()-(z[1]*m).sum(),abs(f[1]-1-hh).max(),abs(hh).mean()*L,2*L,(u.max()-u.min())/2,abs(up).mean()*L/4,sum(row),z2**2+7/6*(y-z2**2)))
    b1=2*(I(w*v*o)-gD*I(w))-I(v*v*wp*wp)-gD*I(o*o)-(ve-gD*nr(e))
    # best possible: replace w0 by nothing (exact minimum over o2 only)
    e2=S.p2*g*g/S.w0; ex=nr(np.sqrt(n[::2])[:,None]*e2[::2])-ve-gD*(I(o*o)-nr(e))
    fin=r.Lam4-g*g*L*L/2-r.alpha*eta-2*r.beta*eta**.5
    print('  g3l4 %.6f >= drop o2 %.6f >= (1) with w0 %.6f >= final %.6f ; eta* at this g %.5f'%(q4,ex,b1,fin,r.eta(g)),flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]: nm,g,nx,K=a.split(','); check(nm,float(g),int(nx),int(K))
