"""usage sweep.py lo hi g1 out.jsonl [h0]: covers [lo,hi] by cells; each line = one certified cell with its certificate"""
import sys, json, time, numpy as np
from fam import Fam; from vcell import cell
def cert(al,g1,M,K,dc,z0=None):
    from scipy.optimize import minimize
    o=Fam(al,g1,M,K); P=o.pfun(.19); Lb=o.Lup*(1+4e-3) if CELLW is None else o.Lup*(1+CELLW)
    best=None
    for z in ([z0] if z0 is not None else [(1.4,1.,.06,.3),(2.,.5,.02,1.)]):
        z=np.array(z,float)
        while o.bound(z,P,Lb,dc)>=1e3: z[0]+=.1
        R=minimize(o.bound,z,args=(P,Lb,dc),method='Nelder-Mead',options=dict(xatol=3e-3,fatol=1e-6,maxiter=120))
        if best is None or R.fun<best.fun: best=R
    val,y,e,_=o.bound(best.x,P,Lb,dc,True); s,be,b2,ta=map(float,best.x); a=[float(t) for t in y[:dc]]+[0.]*(2-dc); chib=a[0]*o.Eb+a[1]*o.mE2
    R=lambda v:[[float(np.round(t,12)) for t in r] for r in np.asarray(v).reshape(K//2,M)]
    return dict(M=M,K=K,a1=a[0],a2=a[1],S=float(s+chib),eta1=float(y[dc]),eta2=float(y[dc+1]),beta=be,beta2=b2,c=float(P['c']),b=.19,chat=float(o.ch),Ls=float(P['l']+.75*(Lb-P['l'])),Lb=float(Lb),ga=[float(ta*t) for t in P['ga']],e=R(e),e1=R(o.e1)),-best.fun,best.x
CELLW=None
if __name__=='__main__':
    lo,hi,g1,out=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),sys.argv[4]; h=float(sys.argv[5]) if len(sys.argv)>5 else .01
    M,K=(int(sys.argv[6]),int(sys.argv[7])) if len(sys.argv)>7 else (8,30); x=lo; z=None; n=0; t0=time.time(); mn=9
    with open(out,'w') as f:
        while x<hi:
            y=min(hi,x+h); CELLW=max(1e-4,3.*(y-x)); C,fl,z1=cert((x+y)/2,g1,M,K,2,z); v=cell(C,x,y,g1)
            if v is not None and v>0:
                z=z1; n+=1; C.update(lo=x,hi=y,g1=g1,bound=float(v.lower())); mn=min(mn,C['bound']); f.write(json.dumps(C)+'\n'); f.flush(); x=y; h*=1.25
                if n%10==0: print(n,'cells up to',x,'h',h,'float',fl,'cert',C['bound'],round(time.time()-t0),'s',flush=True)
            else:
                h/=1.6
                if h<1e-5: print('STUCK at',x,'float',fl); break
    print('done',lo,x,'cells',n,'min bound',mn,round(time.time()-t0),'s')
