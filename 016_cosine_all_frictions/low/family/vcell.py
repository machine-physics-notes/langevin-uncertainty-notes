"""RIGOROUS (Arb): lower bound of Lam4 = g^3 l4 for V = al cos x, all al in a cell, all 0 < g <= g1, from a certificate (exact binary floats). Formula (F) of REPORT.md.
Uses nothing from fam.py except the numbers in the certificate."""
from flint import arb, acb, arb_poly, arb_series, ctx
from functools import lru_cache
ctx.prec=80; ctx.cap=2
# A number is either an arb (al = a point) or a dual number arb_series([value ball over the cell, ball for the derivative in al over the cell])
val_=lambda x:x[0] if isinstance(x,arb_series) else x
def mx(x,y):                                            # max: Lipschitz, derivative in the hull of the two derivatives
    if not isinstance(x,arb_series): return x.max(y)
    return arb_series([x[0].max(y[0]),x[1].union(y[1])])
def ab(x): return mx(x,-x)
NT=5                                                   # Taylor order in al for the certificate sums
A=lambda x:arb(float(x))                                # exact
def hull(lo,hi): lo,hi=A(lo),A(hi); return lo.union(hi)
def bess(al,n):                                         # I_0..I_n(al), 0 <= al <= 3.5, by the series; tail < 2 * (first omitted term)
    out=[]; q=al*al/4
    for k in range(n+1):
        t=arb(1)
        for i in range(1,k+1): t=t*al/(2*i)
        S=t
        for m in range(1,40): t=t*q/(m*(m+k)); S+=t
        out.append(S+(arb_series([arb(0,1)*val_(t).abs_upper()*2,arb(0,1)*t[1].abs_upper()*4]) if isinstance(t,arb_series) else arb(0,1)*t.abs_upper()*2))
    return out
def P(c): return arb_poly(c)
def conv(z): n=len(z); return [sum((z[i]*z[k-i] for i in range(max(0,k-n+1),min(n,k+1))),arb(0)) for k in range(2*n-1)]
def moments(poly,D,w):                                  # sum_k poly_k w_{|k-D|}
    return sum((poly[k]*w[abs(k-D)] for k in range(poly.degree()+1)),arb(0))
class Sums:
    """|sum_m f_m(x) h_m|^2 with weight c_m, integrated against e^{-al cos x}/2pi (NOT normalised by I0): Taylor in al about the centre"""
    def __init__(s,lo,hi,nk,pt):
        s.pt=pt
        s.c=arb((float(lo)+float(hi))/2); s.al=hull(lo,hi); s.e=s.al-s.c; I=bess(s.c,nk+NT+2)
        W=[[(-1)**k*I[k] for k in range(nk+NT+2)]]      # d/dal w_k = -(w_{k-1}+w_{k+1})/2
        for j in range(1,NT): p=W[-1]; W.append([-(p[abs(k-1)]+p[k+1])/2 for k in range(len(p)-1)])
        f=arb(1); s.W=[]
        for j in range(NT):
            if j: f=f*j
            s.W.append([z/f for z in W[j]])
        top=bess(s.al,0)[0]; s.rem=arb(0,1)*(top*s.e.abs_upper()**NT/(f*NT)).abs_upper(); s.rem1=arb(0,1)*(top*s.e.abs_upper()**(NT-1)/f).abs_upper()       # |d^n w_k| <= I0(al)
    def quad(s,F,cm,sine=False):                         # F[m] = list over powers of al of coefficient lists in cos jx (or sin jx); cm[m] weights
        tot=arb(0); c,e=s.c,s.e; acc=[None]*5; D=None
        for f,wt in zip(F,cm):
            n=len(f[0]); D=2*(n-1); np_=len(f)
            # powers of al -> powers of e = al - c
            g=[f[0]] if np_==1 else ([[x+c*y for x,y in zip(f[0],f[1])],f[1]] if np_==2 else [[x+c*y+c*c*z for x,y,z in zip(*f)],[y+2*c*z for y,z in zip(f[1],f[2])],f[2]])
            G=[]
            for h in g:
                z=[arb(0)]*(2*n-1)
                for j in range(n):
                    if sine: z[n-1+j]+=h[j]/2; z[n-1-j]-=h[j]/2
                    else: z[n-1+j]+=h[j]/2; z[n-1-j]+=h[j]/2
                G.append(P(z))
            sg=-wt if sine else wt
            for i in range(len(G)):
                for j in range(len(G)):
                    t=G[i]*G[j]*sg; acc[i+j]=t if acc[i+j] is None else acc[i+j]+t
        res=[arb(0)]*(NT+4); ex=s.pt; pw=[arb(1)]
        for d in range(NT+4): pw.append(pw[-1]*e)
        R0=s.rem; R1=s.rem1; tot=arb(0); dt=arb(0)
        for d,p in enumerate(acc):
            if p is None: continue
            for j in range(NT): res[d+j]+=moments(p,D,s.W[j])
            sa=sum((abs(p[k]) for k in range(p.degree()+1)),arb(0)); tot+=pw[d]*R0*sa; dt+=(pw[d]*R1+(d*pw[d-1]*R0 if d else 0))*sa
        if ex: return res[0]
        v=arb(0); dv=arb(0)
        for d in range(NT+3,-1,-1): v=v*e+res[d]
        for d in range(NT+3,0,-1): dv=dv*e+d*res[d]
        return arb_series([v+tot,dv+dt])
# J(al + y) = sqrt(al) j(z), y = al z, j(z) = 4 sqrt(2(z+2)) E(m = 2/(z+2)); q^2 = al kap, kap = 2z + k0, k0 = 2(1-b). Laplace moments
#   U_m(al) = int_0^inf z^m j/kap e^{-al z} dz,   W_m(al) = int z^m j/sqrt(kap) e^{-al z} dz
def jz(z,an):
    m=2/(z+2)
    if an and not (m.real<1) and m.imag.contains(0): return acb('nan')
    return 4*(2*(z+2)).sqrt(analytic=an)*m.elliptic_e()
EPS=arb(2)**-13; JB=arb(8).union(jz(acb(EPS),False).real)                # j increases, j(0) = 8
@lru_cache(None)
def mom(kind,m,al,b):                                   # al, b exact python floats
    al,k0=A(al),2*(1-A(b))
    def f(z,an):
        k=2*z+k0; return z**m*jz(z,an)*(-al*z).exp()/(k if kind=='U' else k.sqrt(analytic=an))
    cut=[EPS,arb(1)/32,arb(1)/2,arb(4),arb(24),80/al] if al<2 else [EPS,arb(1)/32,arb(1)/2,arb(4),80/al]
    v=sum((acb.integral(f,acb(u),acb(w),rel_tol=arb(2)**-26,abs_tol=arb(2)**-34).real for u,w in zip(cut,cut[1:])),arb(0))
    zb=arb(0).union(EPS); k=2*zb+k0; return v+EPS*zb**m*JB/(k if kind=='U' else k.sqrt()) *(-al*zb).exp()+arb(0,1e-15)
def lap(m,al,b):                                        # m-th moments of the five nonnegative functions j/kap, j, j kap, j (sqrt kap - sqrt k0)^2, j (1 - sqrt(k0/kap))
    U=lambda i:mom('U',m+i,al,b); W=lambda i:mom('W',m+i,al,b); k0=2*(1-A(b)); r=k0.sqrt()
    u=U(0); j=2*U(1)+k0*u; jk=4*U(2)+4*k0*U(1)+k0*k0*u; js=2*W(1)+k0*W(0); return [u,j,jk,jk-2*r*js+k0*j,j-r*W(0)]
def energy_integrals(al,c,lo,b,pt):
    """J1=int J/q^2, J2=int J, J3=int J q^2, J4=int J((q-q0)^2-2(q-q0)/q), all with e^{-y} dy"""
    L=lap(0,c,b)
    if not pt:                                          # f >= 0: 0 <= L'' (al) <= L''(lo'), lo' <= lo
        L1=lap(1,c,b); lp=int(lo*50)/50.; lp=lp if lp<=lo else lp-.02; assert 0<lp<=lo; L2=lap(2,lp,b); e=al[0]-A(c); D=[-(x-e*(arb(0).union(y.abs_upper()))) for x,y in zip(L1,L2)]
        L=[arb_series([x+e*d,d]) for x,d in zip(L,D)]
    r=al.sqrt(); return r*L[0],r*al*L[1],r*al*al*L[2],r*al*(al*L[3]-2*L[4])
def cell(C,lo,hi,g1,full=False):
    """certified lower bound on the whole cell: value at the centre + (al - centre) * derivative ball"""
    c=(float(lo)+float(hi))/2; assert lo<=c<=hi
    v0=form(C,c,c,g1,True,full); 
    if lo==hi: return v0
    v=form(C,lo,hi,g1,False,full); get=(lambda r:r['val'] if isinstance(r,dict) else None) if full else (lambda r:r)
    if get(v0) is None or get(v) is None: return (v0,v) if full else None
    d=get(v); r=get(v0)+(hull(lo,hi)-A(c))*d[1]; return dict(val=r,point=v0,dual=v) if full else r
def form(C,lo,hi,g1,pt,full=False):
    al=A(lo) if pt else arb_series([hull(lo,hi),1]); M,K=C['M'],C['K']; NE=K//2; g=A(g1) if not isinstance(g1,arb) else g1; pi=arb.pi()
    a1,a2,S,eta1,eta2,be,b2,c,b,ch,Ls,Lb=[A(C[k]) for k in ('a1','a2','S','eta1','eta2','beta','beta2','c','b','chat','Ls','Lb')]; ga=[A(z) for z in C['ga']]
    assert be>0 and b2>0 and c>0 and ch>=0 and 0<b<1
    e=[[A(z) for z in r] for r in C['e']]; e1=[[A(z) for z in r] for r in C['e1']]
    n=M+3; Z0=lambda:[arb(0)]*n
    I=bess(al,24); I0=I[0]; r=[(-1)**k*I[k]/I0 for k in range(6)]; Z=(2*pi).sqrt()*2*pi*I0
    sm=Sums(lo,hi,2*n+2,pt)
    def Ag(e):                                          # A e / g1 : per odd m, [al^0 part, al^1 part, al^2 part]
        q={2*i+1:[Z0(),Z0(),Z0()] for i in range(NE+1)}
        for i in range(NE):
            nn=2*i; up=arb(nn+1).sqrt(); dn=arb(nn).sqrt()
            for k in range(1,M+1):
                x=e[i][k-1]/g; q[nn+1][0][k]+=x*k*up
                if nn: q[nn-1][0][k]+=x*k*dn; q[nn-1][1][k-1]+=x*dn/2; q[nn-1][1][k+1]-=x*dn/2
        return q
    U=lambda q:sm.quad([q[m] for m in q],[arb(1)/m for m in q])/I0
    D2=lambda e:sm.quad([[[arb(0)]+e[i]] for i in range(1,NE)],[arb(2*i) for i in range(1,NE)],True)/I0
    q=Ag(e1); q[1][0][0]+=1; L=U(q)+D2(e1)
    if not val_(L)<Lb: return ('Lbar',L) if full else None
    # source Q = a1 vE + a2 vE^2 - S v - Ls P3, P3 = ga0 He3 + ga1 He3 cos x + ga2 He5
    s6=arb(6).sqrt(); s120=arb(120).sqrt(); q=Ag(e)
    q[1][0][0]+=a1*3/2+a2*15/4-S; q[1][1][1]+=a1+3*a2; q[1][2][0]+=a2/2; q[1][2][2]+=a2/2
    q[3][0][0]+=a1*s6/2+a2*s6*5/2-Ls*ga[0]*s6; q[3][1][1]+=a2*s6; q[3][0][1]-=Ls*ga[1]*s6
    q[5][0][0]+=a2*s120/4-Ls*ga[2]*s120
    u2=U(q); De=D2(e)
    # moments of the energy functions: <sigma f, v E^m> = pf*2pi int f (al+y)^m e^-y dy, pf = 2 e^-al/Z
    pf=2*(-al).exp()/Z; q02=2*al*(1-b); q0=q02.sqrt(); G=[(pi/2).sqrt()*(q02/2).exp()*(q0/arb(2).sqrt()).erfc(),arb(1)]
    for j in range(2,10): G.append(q0**(j-1)+(j-1)*G[j-2])      # G_n = int_{q0}^inf q^n e^{-(q^2-q0^2)/2} dq
    def Em(j,m):                                        # int (q^j - q0^j) (al+y)^m e^-y dy, dy = q dq, al + y = q^2/2 + al b
        d=al*b; fac=[1,1,2][m]
        g_=lambda k:{0:lambda:G[k],1:lambda:G[k+2]/2+d*G[k],2:lambda:G[k+4]/4+d*G[k+2]+d*d*G[k]}[m]()
        return g_(j+1)-q0**j*{0:arb(1),1:al+1,2:al*al+2*al+2}[m]
    F=[[pf*2*pi*c*Em(1,m) for m in range(3)],[pf*2*pi*Em(3,m) for m in range(3)]]
    J1,J2,J3,J4=energy_integrals(al,(float(lo)+float(hi))/2,float(lo),C['b'],pt); N00,N01,N11=c*c*pf*J1,3*c*pf*J2,9*pf*J3; p2=c*c*pf*J4
    vp=F[0][0]; l=2*vp-N00; ep=[vp-N00,F[1][0]-N01]; c1,c2,c3_=r[1],(1+r[2])/2,None
    I2=I0*I0; m1=arb(1)/2+al*c1; m2=arb(3)/4+al*c1+al*al*c2; chib=a1*m1+a2*m2; s=S-chib                 # <E>, <E^2>
    Dch=a1*a1+4*a1*a2*(arb(3)/2+al*c1)+4*a2*a2*(arb(15)/4+3*al*c1+al*al*c2)                    # |D chi|^2
    XP=[ga[0]*(2*f[1]-3*f[0])-ga[1]*al*f[0]+ga[2]*(4*f[2]+2*al*al*f[0]-20*f[1]+15*f[0]) for f in F]      # <P3,H_i>
    Pq=ga[0]**2+2*ga[0]*ga[1]*c1+ga[1]**2*c2; Pn=6*Pq+120*ga[2]**2; Ps=2*Pq+24*ga[2]**2                  # |P3|^2, |P3|_*^2
    QH=[a1*f[1]+a2*f[2]-S*f[0]-Ls*x for f,x in zip(F,XP)]
    u2H=u2-2*(eta1*QH[0]+eta2*QH[1])+eta1**2*N00+2*eta1*eta2*N01+eta2**2*N11
    pp=p2-vp*vp*I2; r2=pp-2*XP[0]+Pn; xi=Lb-l; th=Ls-l
    if not (val_(xi)>0 and val_(th)>0 and val_(Lb*I2)<=1 and val_(l)>0 and val_(N00)>0): return ('sign',) if full else None
    k0=(Lb*Lb+Lb*l+l*l)*I2+pp+r2/be; co=2*s-k0-Lb*(1+be)/3; ce=2*s-k0-1-b2
    if not (val_(co)>0 and val_(ce)>0): return ('co,ce',co,ce) if full else None
    c3=2*Ps.sqrt()*mx((th*2/3)*(th/3).sqrt(),ab(xi-th)*xi.sqrt())
    # |al sin x om|_w^2 = al^2 I0 (1/2pi) int e^{al cos x} (sin x (W+chat))^2 dx
    kw=14; Wc=[ch]+[2*(-1)**k*I[k]/I0/k**2 for k in range(1,kw+1)]; sn=[arb(0)]*(kw+2)
    for k,x in enumerate(Wc):                           # sin x cos kx = (sin(k+1)x - sin(k-1)x)/2
        if k==0: sn[1]+=x
        else:
            sn[k+1]+=x/2
            if k>1: sn[k-1]-=x/2
    z=[arb(0)]*(2*len(sn)-1)
    for j,x in enumerate(sn): z[len(sn)-1+j]+=x/2; z[len(sn)-1-j]-=x/2
    pz=conv(z); Ib=bess(al,2*len(sn)); om2=-al*al*I0*sum((x*Ib[abs(k-2*(len(sn)-1))] for k,x in enumerate(pz)),arb(0))
    tail=sum((2*I[k]/I0/k**2 for k in range(kw+1,25)),arb(0))+arb('1e-20'); nom=om2.sqrt()+al*I0*tail
    val=2*(a1*(F[0][1]-m1*vp)+a2*(F[0][2]-m2*vp))-Dch+2*s*ep[0]+2*(eta1*ep[0]+eta2*ep[1])-c3-l*(l*l*I2+pp+r2/be)-(g*Lb*nom)**2/b2-u2H/co-De/ce
    if full: return dict(val=val,L=L,Lb=Lb,u2=u2,u2H=u2H,De=De,p2=p2,vp=vp,l=l,pp=pp,r2=r2,c3=c3,co=co,ce=ce,s=s,nom2=nom**2,N00=N00,N01=N01,N11=N11,ep=ep,Dch=Dch)
    return val
