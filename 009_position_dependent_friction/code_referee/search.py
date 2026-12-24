"""lower bound: Lam4 = 2<u1^2(G1-D)>+<Gamma(r)>, r=u2-u1^2/2 (trapped: u1=0). First term >=0 iff the average over x (weight prop to
e^{-V(x)}) of rho_x<=1, rho_x = int_{E>Vmax} u1^2 e^{-(E-V(x))}dE/v(x) / (m2 sqrt(pi/2)), m2=mean of u1^2 under e^{-E}du1.
Since gam is arbitrary, q_i (friction-weight of level V_i) is independent of position measure. Search sup rho_x over q, levels d_i=Vmax-V_i, d_x."""
import numpy as np; from scipy.optimize import differential_evolution as DE
t=np.linspace(np.log(1e-8),np.log(14),1600); s=np.exp(t); h=t[1]-t[0]; dE=s*s*h; c=np.sqrt(np.pi/2); W=np.exp(-s*s/2)
def rho(q,d,dx):
    vg=(q[:,None]*np.sqrt(s*s+2*d[:,None])).sum(0); f=dE/vg; u=np.cumsum(f)-.5*f
    m2=(u*u*W*f).sum()/(W*f).sum()
    return np.exp(-dx)*(u*u*W*dE/np.sqrt(s*s+2*dx)).sum()/(m2*c),m2
print('sanity flat',rho(np.array([1.]),np.array([0.]),0.))
def dec(p,n):
    q=np.exp(p[:n]); return q/q.sum(),np.exp(p[n:2*n]),np.exp(p[2*n])
if __name__=='__main__':
    out=open('search.txt','w'); ne=0
    def P(*a):
        z=' '.join(map(str,a)); print(z,flush=True); out.write(z+'\n'); out.flush()
    for n in (1,2,3,4):
      for lo,hi in ((-16,5),(-6,5),(-3,3)):
        for seed in range(3):
          def ob(p):
            q,d,dx=dec(p,n); r=rho(q,d,dx)[0]; return (r-1)*-1/np.sqrt(min(1,max(dx,d.max())))
          def ob2(p): return 1-rho(*dec(p,n))[0]
          for nm,o in (('scaled deficit',ob),('1-rho',ob2)):
            R=DE(o,[(-12,0)]*n+[(lo,hi)]*(n+1),seed=seed,maxiter=150,popsize=12,tol=1e-10); ne+=R.nfev
            q,d,dx=dec(R.x,n)
            P(n,(lo,hi),seed,nm,'min',f'{R.fun:.6g}','q',np.round(q,5),'d',d,'dx',dx,'rho',rho(q,d,dx)[0])
    P('evals',ne)
