"""(a) explicit eta*(V) of Theorem G for V = A cos x; (b) test of its steps 5 and 2 with the true phi1 for an asymmetric two-well V."""
from fdesign import *
from scipy.interpolate import interp1d
for A in (.5,1.,1.5,2.):
    s=Fam(A); g=s.t<30; wp=np.where(g,s.wpr0,s.wpr0[g][-1]); wt=cum(s.q,s.wt,s.wpt0); wr=(s.wt*s.wpt0).sum()+cum(s.t,s.wr,wp)
    m=2/s.Zf*(s.wr*wr*s.T*s.eE).sum()+(s.wt*wt*s.Tt*s.eT).sum()/s.Zf; wr-=m; wt-=m
    R=s.wr*wr*s.eE; W=(R.sum()-cum(s.t,s.wr,wr*s.eE))/s.eE; Wt=(R.sum()+(s.wt*wt*s.eT).sum()-cum(s.q,s.wt,wt*s.eT))/s.eT
    dW=np.sqrt(2/s.Zf*(s.wr*W**2*s.eE*(s.T-4*np.pi**2/s.J)).sum()+(s.wt*Wt**2*s.Tt*s.eT).sum()/s.Zf)
    L=2*np.pi; Z=L*iv(0,A); k2=Z*A*L*iv(1,A)/16; al=s.F2+2+2*k2; be=dW+np.sqrt(s.F2)
    es=lambda g0:((np.sqrt(be**2+al*(s.Lam4-g0*g0*L*L/2))-be)/al)**2
    print('A',A,'Lam %.5f Lam4 %.5f |F| %.4f dist %.4f kappa_V^2 %.3f  eta*(g0->0) %.5f eta*(.01) %.5f eta*(.002) %.5f'%(s.Lam,s.Lam4,s.F2**.5,dW,k2,es(0),es(.01),es(.002)))
from k4 import K4
V=[(1.,0.),(.55,.45)]
x=2*np.pi*np.arange(4096)/4096; Vx=np.cos(x)+.55*np.cos(2*x)+.45*np.sin(2*x); Vpx=-np.sin(x)-1.1*np.sin(2*x)+.9*np.cos(2*x); Z=np.exp(-Vx).mean()*2*np.pi
kV=.25*np.sqrt(Z*(Vpx**2*np.exp(Vx)).mean()*2*np.pi)
for g,M,K in ((.4,24,100),(.2,30,160),(.1,40,260),(.05,48,420)):
    S=K4(M,K); D,l4,bad=S.solve(V,g); ph=S.phi.reshape(K,-1)*g; n=np.arange(K)[:,None]; y=(n[::2]*abs(ph[::2])**2).sum(); u=ph[0]+np.sqrt(2)*ph[2]; z2=2*(abs(ph[2])**2).sum()
    print('two wells g',g,'gD %.5f g3l4 %.5f bad %.0e y %.5f'%(g*D,g**3*l4,bad,y),'|u|^2 %.6f <= %.6f'%((abs(u)**2).sum(),z2+(kV*z2**.5+g*np.pi)**2),'u-moment check <u>-<z2>',abs(np.vdot(S.Om[:S.nk],u-np.sqrt(2)*ph[2])))
