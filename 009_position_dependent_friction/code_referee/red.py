"""Energy-diffusion reduction (slow time gt). Per branch: L=(1/T)e^E d_E(A e^-E d_E) +- (2 pi F/T) d_E,
T=oint dx/|v|, A=oint gam|v|dx. Zero flux in E: P=exp(-E +- F u1), u1'(E)=2 pi/A. V=cos x, gam=1+b cos x (times amplitude V0)."""
import numpy as np
from scipy.special import ellipkm1, i0
from scipy.interpolate import CubicSpline
import json
out=open('red.txt','w')
def P(*a):
    s=' '.join(map(str,a)); print(s,flush=True); out.write(s+'\n'); out.flush()
def run_AT(s,V0,b,n=400):
    # x=eps*sinh(w) on [0,pi], Gauss-Legendre in w: resolves both the hilltop layer and O(1) x
    x,wt=np.polynomial.legendre.leggauss(n); s=np.asarray(s,float); A=np.empty_like(s);T=np.empty_like(s)
    for i,S in enumerate(s):
        e=max(1e-12,min(1.,S/np.sqrt(V0))); W=np.arcsinh(np.pi/e); w=(x+1)*W/2; X=e*np.sinh(w); dx=2*wt*W/2*e*np.cosh(w)
        v=np.sqrt(S*S+4*V0*np.sin(X/2)**2); A[i]=((1+b*np.cos(X))*v*dx).sum(); T[i]=(dx/v).sum()
    return A,T
def tr_AT(m,V0,b,n=1200):
    x,w=np.polynomial.legendre.leggauss(n); ph=(x+1)*np.pi/4; w=w*np.pi/4; A=np.empty_like(m)
    r=np.sqrt(V0)
    for i,M in enumerate(m):
        S=np.sin(ph)**2; A[i]=4*(w*(1-b*(1-2*M*S))*4*M*r*np.cos(ph)**2/np.sqrt(1-M*S)).sum()
    return A,4*ellipkm1(1-m)/r
def cumint(z,f): return CubicSpline(z,f).antiderivative()(z)
class R:
    def __init__(o,V0=1.,b=.9,smax=34.,nz=3001):
        o.V0,o.b=V0,b
        z=np.linspace(0,1,nz); z[0]=1e-7; o.z=z; o.s=smax*z**3; o.dE=o.s*3*smax*z**2
        o.E=V0+o.s**2/2; o.A,o.T=run_AT(o.s,V0,b); o.u=cumint(z,2*np.pi/o.A*o.dE)
        m=1-np.linspace(1,0,1501)**3; m=np.clip(m,1e-13,1-1e-13); q=np.linspace(0,1,1501); o.q=q; o.m=m
        o.Et=V0*(2*m-1); o.dEt=2*V0*3*(1-q)**2; o.At,o.Tt=tr_AT(m,V0,b)
    def drive(o,F):
        lp=-o.E+F*o.u; k=lp.argmax(); sh=lp[k]; Pp=np.exp(lp-sh); Pm=np.exp(-o.E-F*o.u-sh); Pt=np.exp(-o.Et-sh)
        I=lambda f:cumint(o.z,f*o.dE); It=lambda f:cumint(o.q,f*o.dEt)
        Z=I(o.T*(Pp+Pm))[-1]+It(o.Tt*Pt)[-1]; w=2*np.pi*I(Pp-Pm)[-1]/Z
        ft=It(o.Tt*w*Pt); g=I((o.T*w+2*np.pi)*Pm); fm=-(g[-1]-g)
        g=I((o.T*w-2*np.pi)*Pp); fp1=ft[-1]-fm[0]+g; fp2=-(g[-1]-g); cons=abs(fp1-fp2).max()
        fp=np.where(np.arange(len(g))<=k,fp1,fp2)
        def sq(f,A,p): return np.where(p>1e-280,f*f/(A*np.maximum(p,1e-290)),0)
        cut=lp-sh>-60; cut|=np.arange(len(g))<=k
        mm=(-o.E-F*o.u-sh)>max(-600,(-o.E-F*o.u-sh)[0]-60)
        D=(I(np.where(cut,sq(fp,o.A,Pp),0))[-1]+I(np.where(mm,sq(fm,o.A,Pm),0))[-1]+It(sq(ft,o.At,Pt))[-1])/Z
        return w,D,F*D/w,cons
    def eq(o):
        p=np.exp(-o.E+o.V0);pt=np.exp(-o.Et+o.V0); I=lambda f:cumint(o.z,f*o.dE); It=lambda f:cumint(o.q,f*o.dEt)
        Z=2*I(o.T*p)[-1]+It(o.Tt*pt)[-1]; Zex=np.sqrt(2*np.pi)*2*np.pi*i0(o.V0)*np.exp(o.V0)
        D=2*I(2*np.pi*o.u*p)[-1]/Z; g=I((o.T*D-2*np.pi*o.u)*p); ph=-(g[-1]-g); ft=It(o.Tt*D*pt)
        G=(2*I(np.where(p>1e-18,ph**2/(o.A*p),0))[-1]+It(ft**2/(o.At*pt))[-1])/Z; u2=2*I(o.T*o.u**2*p)[-1]/Z
        low=2*(2*I(o.u**2*4*np.pi**2/o.A*p)[-1]/Z-D*u2)
        return dict(Zratio=Z/Zex,vertex=2*ph[0]-ft[-1],D=D,Lam4=G-D*u2,lower=low)
if __name__=='__main__':
    for nz in (1501,3001):
        r=R(nz=nz)
        for F in (4,5,5.5,6,6.5,7,8,12,20): 
            x=r.drive(F); P('nz',nz,'F',F,'<w>=%.6f D=%.6f q=%.6f cons=%.1e'%x,'asym 1-1.8/F^2=%.6f'%(1-1.8/F**2),'(1-q)F^2=%.4f'%((1-x[2])*F*F))
    r=R(b=0.)
    for F in (2,6,12,20): P('const gam F',F,r.drive(F))
    r=R(b=-.9)
    for F in (6,12,20): P('gam=1-.9cos F',F,r.drive(F))
    for V0 in (.01,.05,.1,.2,.43,1,2,4):
        for b in (-.99,-.5,0,.5,.9,.99): P('Lam4 V0',V0,'b',b,{k:round(float(v),6) for k,v in R(V0,b,smax=14,nz=1501).eq().items()})
