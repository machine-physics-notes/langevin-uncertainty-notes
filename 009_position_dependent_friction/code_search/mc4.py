"""direct equilibrium Langevin (BAOAB + exact OU with local friction): fourth cumulant growth rate/24. V=-U cos x, gam=g(1+a cos x)"""
import numpy as np, numba as nb, json, math
@nb.njit(fastmath=True)
def sim(n,U,g,a,dt,k1,k2,seed):
    np.random.seed(seed); A=np.zeros(n);C=np.zeros(n)
    for i in range(n):
        while True:
            x=2*np.pi*np.random.random()
            if np.random.random()<math.exp(U*math.cos(x)-U): break
        v=np.random.normal(); x0=x; F=-U*math.sin(x)
        for k in range(k2):
            v+=.5*dt*F; x+=.5*dt*v
            c=math.exp(-g*(1+a*math.cos(x))*dt); v=c*v+math.sqrt(1-c*c)*np.random.normal()
            x+=.5*dt*v; F=-U*math.sin(x); v+=.5*dt*F
            if k==k1-1: A[i]=x-x0
        C[i]=x-x0
    return A,C
def k4(z): m2=(z*z).mean(-1); return (z**4).mean(-1)-3*m2*m2     # mean is zero by symmetry
out=[]
for nm,U,a,dt,n,ref in (('posdep',.43,.9,.1,5000000,-.128216),('posdep',.43,.9,.05,4000000,-.128216),('control const',.43,0.,.1,1000000,.661559),('control free',0.,0.,.1,1000000,0.)):
    T1,T2=6.,14.; A,C=sim(n,U,1.,a,dt,round(T1/dt),round(T2/dt),int(1e4*dt)+3)
    f=lambda A,C:(k4(C)-k4(A))/(24*(T2-T1)); A2=A.reshape(100,-1);C2=C.reshape(100,-1)
    est=f(A,C); se=f(A2,C2).std(ddof=1)/10; D=((C*C).mean()-(A*A).mean())/(2*(T2-T1))
    out.append(dict(case=nm,U=U,a=a,g=1,dt=dt,paths=n,T1=T1,T2=T2,lam4=float(est),se=float(se),sigma=float(est/se),D=float(D),solver=ref)); print(out[-1],flush=True)
    json.dump(out,open(r'mc4.json','w'),indent=1)
