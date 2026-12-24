import numpy as np, numba as nb, sys, json, math, time
from fp import P
from scipy.special import ive
nb.set_num_threads(4)
@nb.njit(parallel=True,fastmath=False)
def sim(a,b,f,g,kap,x0,I0,dt,nburn,nblk,B,NP,seed,x_init):
    X=np.empty((NP,B+1)); 
    a1,a2,a3=a; b2,b3=b[1],b[2]
    cs,sn=math.cos(x0),math.sin(x0)
    def_h=dt/2
    for i in nb.prange(NP):
        np.random.seed(seed+i)
        x=x_init if i%2 else np.random.random()*2*np.pi
        v=np.random.normal()
        x_off=0.
        s,c=math.sin(x),math.cos(x)
        s2=2*s*c;c2=c*c-s*s;s3=s2*c+c2*s;c3=c2*c-s2*s
        F=f+a1*s+2*a2*s2+3*a3*s3-2*b2*c2-3*b3*c3
        for k in range(B+1):
            for _ in range(nburn if k==0 else nblk):
                v+=def_h*F; x+=def_h*v
                G=g*math.exp(kap*(math.cos(x)*cs+math.sin(x)*sn-1))/I0
                e=math.exp(-G*dt); v=e*v+math.sqrt(1-e*e)*np.random.normal()
                x+=def_h*v
                s,c=math.sin(x),math.cos(x)
                s2=2*s*c;c2=c*c-s*s;s3=s2*c+c2*s;c3=c2*c-s2*s
                F=f+a1*s+2*a2*s2+3*a3*s3-2*b2*c2-3*b3*c3
                v+=def_h*F
            X[i,k]=x
    return X
def run(p,dt,NP=40000,burn=150.,blk=50.,B=12,seed=1):
    t=time.time()
    X=sim(np.array(p['a'],float),np.array(p['b'],float),p['f'],p['g'],p['kap'],p['x0'],ive(0,p['kap']),dt,round(burn/dt),round(blk/dt),B,NP,seed,5.93783)
    T=blk*B; v=(X[:,-1]-X[:,0])/T; vm=v.mean(); res=dict(dt=dt,NP=NP,v=vm,ve=v.std()/NP**.5,D={})
    for m in (1,2,4,6,12):
        d=X[:,m::m]-X[:,:-m:m]-vm*blk*m; q=(d**2).mean(1)/(2*blk*m)
        D=q.mean(); e=q.std()/NP**.5; res['D'][blk*m]=(D,e)
    d=X[:,1:]-X[:,:-1]; res['min_block_disp']=d.min(); res['max']=d.max(); res['mean_block']=d.mean()
    D,e=res['D'][blk*4]; res['Q2']=p['f']*D/vm; res['Q2e']=p['f']*e/vm; res['sec']=time.time()-t
    # trapped vs uniform start in burn-in
    res['v_wellstart']=v[1::2].mean(); res['v_unif']=v[0::2].mean()
    return res
if __name__=="__main__":
    g,k,x0=P['g'],P['kap'],P['x0']
    J=[("D1",P,.01),("D1",P,.005),("D1",P,.0025),("D3",dict(P,kap=0.),.005),("D4",dict(P,kap=k/2),.005),("D5",dict(P,g=2*g),.01),("D5",dict(P,g=2*g),.005),("D6+",dict(P,x0=x0+.15),.005),("D6-",dict(P,x0=x0-.3),.005)]
    R=[]
    for i,(n,p,dt) in enumerate(J):
        r=run(p,dt,seed=10**6*(i+1)); r['name']=n; R.append(r); print(json.dumps(r,default=float),flush=True)
        json.dump(R,open("sim.json","w"),default=float,indent=1)
