"""Referee's own full-dynamics solver: tilted Kramers operator, Fourier x Hermite, block Thomas elimination.
P=sum_n c_n(x) h_n(v) phi(v):  dc_n/dt=-n g c_n - sqrt(n+1) d c_{n+1} - sqrt(n)(d+V'-f)c_{n-1};  v P -> sqrt(n+1)c_{n+1}+sqrt(n)c_{n-1}"""
import numpy as np, sys, time
def solve(a,b,g,f,M,N,order=4):
    nk=2*M+1; k=np.arange(-M,M+1); D=np.diag(1j*k); W=np.zeros((nk,nk),complex)
    for j,(aj,bj) in enumerate(zip(a,b),1):      # V' = sum -j a sin + j b cos
        cp=(-j*aj/(2j)+j*bj/2); cm=(j*aj/(2j)+j*bj/2)
        W+=np.diag(np.full(nk-j,cp),-j)+np.diag(np.full(nk-j,cm),j)
    I=np.eye(nk); Lo=-(D+W-f*I); Up=-D; sq=np.sqrt(np.arange(N+2))
    # eq n: sq[n] Lo c_{n-1} - n g c_n + sq[n+1] Up c_{n+1} = r_n.  eliminate from n=N to 0: c_n = X_n c_{n-1} + y_n
    X=[None]*(N+1); Si=[None]*(N+1); Xn=None
    for n in range(N,0,-1):
        A=-n*g*I+0j
        if Xn is not None: A=A+sq[n+1]*(Up@Xn)
        Si[n]=np.linalg.inv(A); Xn=-sq[n]*(Si[n]@Lo); X[n]=Xn
    A0=sq[1]*(Up@X[1]); A0[M,:]=0; A0[M,M]=1; A0i=np.linalg.inv(A0)
    def lin(r,nrm):
        y=np.zeros((N+2,nk),complex)
        for n in range(N,0,-1): y[n]=Si[n]@(r[n]-sq[n+1]*(Up@y[n+1]))
        r0=r[0]-sq[1]*(Up@y[1]); r0[M]=nrm
        c=np.zeros((N+1,nk),complex); c[0]=A0i@r0
        for n in range(1,N+1): c[n]=X[n]@c[n-1]+y[n]
        return c
    def vm(c):
        o=np.zeros_like(c); o[:-1]+=sq[1:N+1,None]*c[1:]; o[1:]+=sq[1:N+1,None]*c[:-1]; return o
    P=[lin(np.zeros((N+1,nk),complex),1.)]; th=[0]
    for i in range(1,order+1):
        vP=vm(P[i-1]); th.append(vP[0,M].real)
        if i==order: break
        P.append(lin(-vP+sum(th[j]*P[i-j] for j in range(1,i+1)),0.))
    return th[1:], np.abs(P[-1][-1]).max()
if __name__=="__main__":
    print("flat check",solve([0],[0],.5,.3,2,30)[0],"expect v=.6 D=2")
    C=([1],[0])
    for g,M,N in ((.1,24,160),(.1,32,240),(.05,32,300),(.025,40,400),(.0125,40,500),(.0125,56,800),(.00625,64,1100),(.003125,72,1600)):
        t=time.time();a,_=solve(*C,g,0.,M,N); b,_=solve(*C,g,g,M,N,2)
        print("g",g,M,N,"gD %.7f g3lam4 %.7f | F=1 v/F %.6f Q/2 %.6f"%(g*a[1],g**3*a[3],b[0],g*b[1]/b[0]),"t%.0f"%(time.time()-t),flush=True)
