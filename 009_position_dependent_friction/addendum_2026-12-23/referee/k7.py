from spec import *
from scipy.optimize import brentq
x=2*np.pi*(np.arange(4000)+.5)/4000; h=x[1]-x[0]
def law(V,gam,F):
    Vx=V(x);gx=gam(x);Vm=Vx.max()
    p=lambda E:np.sqrt(2*(E-Vx)); J=lambda E:(gx*p(E)).sum()*h; T=lambda E:(1/p(E)).sum()*h
    E=brentq(lambda E:J(E)-2*np.pi*F,Vm+1e-6,1e6)
    Tp=-(p(E)**-3).sum()*h; Jp=(gx/p(E)).sum()*h
    return E,(Tp/T(E)*J(E)/Jp)**2, np.sqrt(J(E)/Jp)
def averaged(V,gam,F,nE=6000):
    """g->0 limit at fixed F: energy diffusion on three branches (+,-,trapped); q'/q = +-2 pi F/J - 1 (running), -1 (trapped)."""
    Vx=V(x);gx=gam(x);Vm=Vx.max();V0=Vx.min();Es=law(V,gam,F)[0];sd=law(V,gam,F)[2]
    E=Vm+np.concatenate([[0],np.geomspace(1e-7,Es-Vm+12*sd,nE)]); E[0]=Vm+1e-9
    P=np.sqrt(2*np.maximum(E[:,None]-Vx,1e-12)); J=(gx*P).sum(1)*h; T=(1/P).sum(1)*h
    mid=lambda a:.5*(a[1:]+a[:-1]); dE=np.diff(E)
    Tq=lambda q:(mid(T*q)*dE)
    lp=np.concatenate([[0],np.cumsum((2*np.pi*F/mid(J)-1)*dE)]); lm=np.concatenate([[0],np.cumsum((-2*np.pi*F/mid(J)-1)*dE)])
    s=lp.max(); qp=np.exp(lp-s); qm=np.exp(lm-s)
    # trapped weight = int over E<Vm of T_orbit e^{Vm-E} = phase-space integral
    vv=np.linspace(-np.sqrt(2*(Vm-V0)),np.sqrt(2*(Vm-V0)),2001); H=vv[:,None]**2/2+Vx[::10]
    Zt=(np.exp(Vm-H-s)*(H<Vm)).sum()*(vv[1]-vv[0])*h*10
    Zp=Tq(qp).sum();Zm=Tq(qm).sum();Z=Zp+Zm+Zt
    vb=2*np.pi*(((mid(qp)-mid(qm))*dE).sum())/Z
    # K(E)=int_E^inf (sigma 2pi - T vb) q ; gJ q chi' = K ; D g= sum int K^2/(J q)
    def br(q,sg):
        c=(sg*2*np.pi*mid(q)-mid(T*q)*vb)*dE; K=np.concatenate([np.cumsum(c[::-1])[::-1],[0]]); return K,(mid(K**2/(J*np.maximum(q,1e-300)))[:-60]*dE[:-60]).sum()
    Kp,Dp=br(qp,1);Km,Dm=br(qm,-1)
    # trapped: K = -vb*int_{E'<E}..., integrate with action-type J_orbit
    Et=np.linspace(V0+1e-6,Vm,1500);Ar=np.array([(np.sqrt(2*np.maximum(e-Vx,0))).sum()*h for e in Et]);Jt=2*np.array([(gx*np.sqrt(2*np.maximum(e-Vx,0))).sum()*h for e in Et])
    q=np.exp(Vm-Et-s);dA=2*np.diff(Ar);m=np.concatenate([[0],np.cumsum(mid(q)*dA)])*vb
    Dt=(mid(m**2/(np.maximum(Jt,1e-12)*q))[1:]*np.diff(Et)[1:]).sum()
    gD=(Dp+Dm+Dt)/Z
    return dict(Q2=F*gD/vb,Dparts=(F*Dp/Z/vb,F*Dm/Z/vb,F*Dt/Z/vb),vb=vb,Ptrap=Zt/Z,Pminus=Zm/Z,closure=(Kp[0]+Km[0]-m[-1])/vb/Z)
if __name__=='__main__':
    from scipy.special import i0
    A=8.;k=5.;V=lambda x:A*np.cos(x);gam=lambda x:np.exp(k*np.cos(x))/i0(k)
    for F in (6.,8.,10.,14.,20.,40.):
        E,l,sd=law(V,gam,F);a=averaged(V,gam,F);a2=averaged(V,gam,F,12000)
        print(f'F={F} E*={E:.2f} sdE/(E*-Vmax)={sd/(E-A):.3f} law={l:.5f} exact g->0 limit={a["Q2"]:.5f} (finer {a2["Q2"]:.5f}) parts={np.round(a["Dparts"],4)} Ptrap={a["Ptrap"]:.2e} closure={a["closure"]:.1e}',flush=True)
    dV=lambda x:-A*np.sin(x)
    for g,F,cs in ((.4,10.,((41,80),(61,140))),(.1,10.,((41,100),(61,180),(61,240))),(.05,10.,((41,160),(51,260))),(.02,10.,((41,220),(41,400)))):
        for M,N in cs:
            q,vb,D,e=Q2(dV,lambda x:g*gam(x),g*F,10.5,M,N)
            print(f'full g={g} F={F} M={M} N={N} v={vb:.5f} D={D:.5f} Q/2={q:.6f}',flush=True)
