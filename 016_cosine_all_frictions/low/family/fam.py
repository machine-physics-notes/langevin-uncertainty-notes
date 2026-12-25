"""floating point search for V = al cos x. Nothing here is part of the proof. usage fam.py al g1 M K [dchi]"""
import sys, json, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.special import iv, ellipkm1, ellipe
from scipy.optimize import minimize
pi=np.pi
xg,wg=np.polynomial.legendre.leggauss(30); ed=np.concatenate([[0],np.geomspace(1e-5,1,25),np.arange(1.25,8.1,.25)])
S_=np.concatenate([(b-a)/2*xg+(a+b)/2 for a,b in zip(ed,ed[1:])]); WS=np.concatenate([(b-a)/2*wg for a,b in zip(ed,ed[1:])])
class Fam:
    def __init__(o,al,g1,M,K):
        o.al,o.g1,o.M,o.K=al,g1,M,K; o.I0=iv(0,al); o.Z=np.sqrt(2*pi)*2*pi*o.I0
        E=al+S_**2; o.E=E; o.J=4*np.sqrt(2*(E+al))*ellipe(2*al/(E+al)); o.T=4/np.sqrt(2*(E+al))*ellipkm1(S_**2/(E+al)); o.wt=WS*2*S_*np.exp(-E)*2/o.Z
        m1=M+2; k=np.arange(m1); I=lambda j:(-1.)**j*iv(abs(j),al)/o.I0
        o.Gc=(I(k[:,None]-k)+I(k[:,None]+k))/2; ks=np.arange(1,M+1); o.Gs=(I(ks[:,None]-ks)-I(ks[:,None]+ks))/2
        d=np.zeros((m1,M)); sn=np.zeros((m1,M))
        for j in ks: d[j,j-1]=j; sn[j-1,j-1]+=al/2; sn[j+1,j-1]-=al/2
        ne=np.arange(0,K,2); no=np.arange(1,K+1,2); o.no=no; Ne,No=len(ne),len(no)
        U=sp.diags(np.sqrt(ne+1.),0,shape=(No,Ne)); Dn=sp.diags(np.sqrt(ne[1:]*1.),1,shape=(No,Ne))
        o.A=(sp.kron(U,d)+sp.kron(Dn,d+sn)).tocsc(); o.Wo=sp.kron(sp.diags(1/no),o.Gc).tocsc(); o.We=sp.kron(sp.diags(ne*1.),o.Gs).tocsc()
        o.AA=(o.A.T@o.Wo@o.A/g1**2).tocsc(); o.AW=o.A.T@o.Wo/g1
        o.Eb=.5-al*iv(1,al)/o.I0
        def H(c):                                  # rows: coefficient of h_n (n odd) , columns cos kx
            z=np.zeros((No,m1))
            for (n,j),x in c.items(): z[(n-1)//2,j]+=x
            return z.ravel()
        s6=6**.5; s120=120**.5; o.v=H({(1,0):1.}); o.vE=H({(3,0):s6/2,(1,0):1.5,(1,1):al})
        # v^5 = sqrt120 h5 + 10 sqrt6 h3 + 15 h1 ; vE^2 = v^5/4 + v^3 al cos + v al^2 cos^2
        o.vE2=H({(5,0):s120/4,(3,0):2.5*s6,(1,0):15/4+al*al/2,(3,1):al*s6,(1,1):3*al,(1,2):al*al/2})
        o.w=[H({(3,0):s6}),H({(3,1):s6}),H({(5,0):s120})]; o.Gf=sp.kron(sp.eye(No),o.Gc).tocsc()
        rc=lambda j:I(j); c1,c2,c3=rc(1),(1+rc(2))/2,(3*rc(1)+rc(3))/4
        o.mE2=3/4+al*c1+al*al*c2; o.D12=1*2*(1.5+al*c1); o.D22=4*(15/4+3*al*c1+al*al*c2)      # <E^2>, 2<v^2 E>, 4<v^2 E^2>
        o.lu1=splu((o.AA+o.We).tocsc()); r=-o.AW@o.v; o.e1=o.lu1.solve(r); o.Lup=o.v@(o.Wo@o.v)-r@o.e1
        kk=np.arange(1,40); f=2*(-1.)**kk*iv(kk,al)/o.I0/kk**2; x=2*pi*(np.arange(1024)+.5)/1024; Wh=np.cos(np.outer(x,kk))@f; dW=-np.sin(np.outer(x,kk))@(f*kk)
        om=lambda ch:o.I0*al*al*(np.exp(al*np.cos(x))*(np.sin(x)*(Wh+ch))**2).mean()
        R=minimize(lambda z:om(z[0]),[al*.8]); o.ch=max(0,round(float(R.x[0]),3)); o.w2=om(o.ch)
    def pfun(o,b):                                 # p = c (q - q0), q = sqrt(2(E-b al)), q0 = q(al);  H = combination of p and q^3 - q0^3
        q=np.sqrt(2*(o.E-b*o.al)); q0=np.sqrt(2*o.al*(1-b)); vp=(2*pi*(q-q0)*o.wt).sum(); Dp=(o.J/q**2*o.wt).sum(); c=vp/Dp
        F=np.array([c*(q-q0),q**3-q0**3]); d=np.array([c/q,3*q]); ip=lambda i,m:(2*pi*F[i]*o.E**m*o.wt).sum()
        me=[1,o.Eb,o.mE2]; qH=np.array([[ip(i,m)-me[m]*ip(i,0) for i in (0,1)] for m in (1,2)]+[[ip(i,0) for i in (0,1)]])
        N=(d*o.J*o.wt)@d.T
        # p' = LS projection of p on {He3, He3 cos x, He5} ; <s f(E), v^3> = 2<sf,vE>, <sf, v^3 cos x> = -al <sf,v>, <sf, v cos x> = 0, <sf,v^5> = 4<sf,vE^2> + 2 al^2 <sf,v>
        pw=lambda i:np.array([2*ip(i,1)-3*ip(i,0),-o.al*ip(i,0),4*ip(i,2)+2*o.al**2*ip(i,0)-20*ip(i,1)+15*ip(i,0)])
        B=np.array(o.w).T; GG=B.T@(o.Gf@B); ga=np.linalg.solve(GG,pw(0)); Pp=B@ga
        qH=np.vstack([qH,[ga@pw(0),ga@pw(1)]])
        return dict(c=c,vp=ip(0,0),l=2*ip(0,0)-N[0,0],p2=(o.T*F[0]**2*o.wt).sum(),qH=qH,N=N,ep=qH[2]-N[0],b=b,ga=ga,Pp=Pp,Pn=Pp@(o.Gf@Pp),Ps=Pp@(o.Wo@Pp))
    def bound(o,z,P,Lb,dc,full=False,nh=2):
        s,be,b2,ta=z
        if min(be,b2)<=0: return 1e3
        l,I2=P['l'],o.I0**2; pp=P['p2']-P['vp']**2*I2; r2=pp+(ta*ta-2*ta)*P['Pn']; kl=l*l*I2+pp+r2/be; k0=(Lb*Lb+Lb*l+l*l)*I2+pp+r2/be; Ls=l+.75*(Lb-l); c3=.5*(Lb-l)**1.5*abs(ta)*P['Ps']**.5
        co=2*s-k0-Lb*(1+be)/3; ce=2*s-k0-1-b2
        if co<1e-3 or ce<1e-3: return 1e3
        ix=list(range(dc))+[2,3]; src=np.array([o.vE-o.Eb*o.v,o.vE2-o.mE2*o.v][:dc]+[o.v,P['Pp']]).T; lu=splu((o.AA/co+o.We/ce).tocsc()); r=-(o.AW@src)/co; e=lu.solve(r); W=src.T@(o.Wo@src)/co-r.T@e
        q=P['qH'][ix][:,:nh]; N=P['N'][:nh,:nh]; ep=P['ep'][:nh]; X=P['qH'][:dc,0]; D=np.array([[1,o.D12],[o.D12,o.D22]])[:dc,:dc]
        # maximise 2aX - aDa + 2 eta ep - f W f + 2 f q eta/co - eta N eta/co , f=(a,-s,-l ta)
        n=dc+nh; Mx=np.zeros((n,n)); Mx[:dc,:dc]=D+W[:dc,:dc]; Mx[:dc,dc:]=-q[:dc]/co; Mx[dc:,:dc]=-q[:dc].T/co; Mx[dc:,dc:]=N/co
        g=np.array([-s,-Ls*ta]); h=np.concatenate([X-W[:dc,dc:]@g,ep+q[dc:].T@g/co]); y=np.linalg.solve(Mx,h); f=np.append(y[:dc],g)
        val=h@y-g@W[dc:,dc:]@g-P['l']*kl+2*s*(P['l']-P['vp'])-(o.g1*Lb)**2*o.w2/b2-c3
        if full: return val,y,e@f,(co,ce)
        return -val
    def best(o,dc=1,b=.19,z0=(1.4,1.,.06,.3)):
        P=o.pfun(b); Lb=o.Lup*1.001; best=None
        for z in (z0,(2.,.5,.02,1.)):
            z=np.array(z); 
            while o.bound(z,P,Lb,dc)>=1e3: z[0]+=.2
            R=minimize(o.bound,z,args=(P,Lb,dc),method='Nelder-Mead',options=dict(xatol=2e-3,fatol=1e-5,maxiter=500))
            if best is None or R.fun<best.fun: best=R
        return best,P,Lb
def lam4red(o):                                    # reduced l2 by Ritz check
    q=2*pi/o.J; return ((2*pi)**2/o.J*o.wt).sum()
if __name__=='__main__':
    al,g1,M,K=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); dc=int(sys.argv[5]) if len(sys.argv)>5 else 1
    o=Fam(al,g1,M,K); R,P,Lb=o.best(dc); print('al',al,'g1',g1,M,K,'dc',dc,'Lup %.5f Lred %.5f l %.5f p2 %.4f'%(o.Lup,lam4red(o),P['l'],P['p2']),'bound %.5f'%-R.fun,'z',R.x.round(3),'c %.3f'%P['c'],'a',o.bound(R.x,P,Lb,dc,True)[1],'co,ce',np.round(o.bound(R.x,P,Lb,dc,True)[3],3),flush=True)
