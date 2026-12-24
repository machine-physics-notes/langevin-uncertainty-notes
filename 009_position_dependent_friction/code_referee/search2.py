"""min over friction distribution q (atoms at d=0 and n free levels) of 1-rho_x at FIXED d_x (incl. 0)."""
from search import *
import sys
if __name__=='__main__':
    out=open('search2.txt','w')
    for dx in (0,1e-6,1e-4,1e-3,1e-2,.03,.1,.3,1,3):
        for n in (1,2,3):
            best=None
            for seed in range(3):
                def dc(p):
                    q=np.append(1.,np.exp(p[:n])); return q/q.sum(),np.append(0.,np.exp(p[n:]))
                def ob(p): return 1-rho(*dc(p),dx)[0]
                R=DE(ob,[(-14,14)]*n+[(-16,6)]*n,seed=seed,maxiter=60,popsize=12,tol=1e-10)
                if best is None or R.fun<best.fun: best=R
            q,d=dc(best.x); z=f'dx={dx} n={n} min(1-rho)={best.fun:.6g} /sqrt(dx)={best.fun/np.sqrt(dx) if dx else 0:.4f} q={np.round(q,6)} d={d}'
            print(z,flush=True); out.write(z+'\n'); out.flush()
