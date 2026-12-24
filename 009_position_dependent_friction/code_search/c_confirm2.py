"""equilibrium lam4<0 with position-dependent friction: convergence (solver1), finite-force route (solver2), exp family scan"""
import sys,json; sys.path.insert(0,r'.')
from solver1 import *; from solver2 import driven2
c=np.cos; out={}
for nm,U,a,g in (('main',.43,.9,1.),('g=0.5',.29,.9,.5),('g=0.1 a=.3',.02,.3,.1),('CONTROL const friction',.43,0.,1.),('CONTROL friction on maxima',.43,-.9,1.),('CONTROL free',0.,0.,1.)):
    t1=[]; 
    for Nx,N in ((21,15),(31,30),(41,60),(61,100),(81,200)):
        D,l,t=solve(lambda x:-U*c(x),g,Nx,N,lambda x:1+a*c(x)); t1.append([Nx,N,float(D),float(l),float(t)])
    t2=[]
    for M,N in ((10,30),(20,70),(30,120)):
        for r in (.2,.1,.05):
            f=r*g; J,D,t=driven2({1:(-U,0.)},{0:(g,0.),1:(g*a,0.)},f,M,N); t2.append([M,N,f,float(f*D/J),float((f*D/J-1)*D/f**2)])
    e=(4*t2[-1][4]-t2[-2][4])/3
    out[nm]=dict(U=U,a=a,g=g,solver1=t1,finite_force=t2,finite_force_extrapolated_lam4=e); print(nm,U,a,g); [print('  s1',z) for z in t1]; [print('  s2',z) for z in t2[3:]]; print('  extrapolated lam4 (solver2)',e,flush=True)
out['expfam']=[]
xf=grid(2000)
for U in (.2,.4,.6,.8,1.,1.3):
    nm=np.exp(2*U*c(xf)).mean(); row=[]
    for g in (.1,.2,.5,1,2,4,8,16):
        D,l,t=solve(lambda x:-U*c(x),g,61,int(50+20/g**.75),lambda x:np.exp(2*U*c(x))/nm); row.append((g,round(float(l*g*g/D),5),round(float(l/D),5),'%.0e'%t)); out['expfam'].append(dict(U=U,g=g,lam4g2_over_D=float(l*g*g/D),lam4_over_D=float(l/D),tail=float(t)))
    print('gam~e^-2V',U,row,flush=True)
json.dump(out,open(r'c_confirm2.json','w'),indent=1)
