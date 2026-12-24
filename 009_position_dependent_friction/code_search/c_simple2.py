import sys,json; sys.path.insert(0,r'.')
from solver1 import *
from scipy.optimize import minimize_scalar
c=np.cos; out=dict(expfam=[],cosfam=[])
def l(V,G,g,Nx=61,N=None):
    N=N or int(36+16/g**.75); D,l4,t=solve(V,g,Nx,N,G); return float(l4*g*g/D),float(g*D),t
xf=grid(2000)
for U in (.1,.3,.6,1,1.5,2):          # friction = exp(-V)/norm, V=U cos x
    nm=np.exp(-U*c(xf)).mean(); row=[]
    for g in (.05,.1,.2,.5,1,2,5,10,30):
        r=l(lambda x:U*c(x),lambda x:np.exp(-U*c(x))/nm,g); row.append((g,round(r[0],6),'%.0e'%r[2])); out['expfam'].append(dict(U=U,g=g,lam4g2_over_D=r[0],gD=r[1],tail=r[2]))
    print('gam~e^-V U',U,row,flush=True)
for a in (.3,.6,.9,.99):              # V=-U cos x, gam=1+a cos x (friction at the minimum), best U
    row=[]
    for g in (.05,.1,.2,.5,1,2,5):
        N=int((36+16/g**.75)*(1.6 if a>.95 else 1))
        m=minimize_scalar(lambda U:l(lambda x:-U*c(x),lambda x:1+a*c(x),g,61,N)[0],bounds=(0,3),method='bounded',options=dict(xatol=1e-3))
        r=l(lambda x:-m.x*c(x),lambda x:1+a*c(x),g,81,int(N*1.4)); row.append((g,round(m.x,3),round(r[0],6),'%.0e'%r[2])); out['cosfam'].append(dict(a=a,g=g,U=m.x,lam4g2_over_D=r[0],coarse=m.fun,gD=r[1],tail=r[2]))
    print('a',a,row,flush=True)
json.dump(out,open(r'c_simple2.json','w'),indent=1,default=float)
