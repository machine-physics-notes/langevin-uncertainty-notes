"""V=U cos x, gam=1+a cos x (mean 1), full solver, zero force. quadratic form lam4 = A U^2 + B U a + C a^2 at small U,a ; then finite scan"""
import sys,json; sys.path.insert(0,r'.')
from solver1 import *
c=np.cos; out=dict(quadratic=[],scan=[])
def l(U,a,g): 
    D,l4,t=solve(lambda x:U*c(x),g,41 if g>=.1 else 61,int(30+14/g**.75),lambda x:1+a*c(x)); return l4,D,t
for g in (.05,.1,.2,.5,1,2,5,20):
    e=.03; k=g**3/e**2
    A=l(e,0,g)[0]*k;C=l(0,e,g)[0]*k;P=l(e,e,g)[0]*k;M=l(e,-e,g)[0]*k;Bq=(P-M)/2
    out['quadratic'].append(dict(g=g,A=A,B=Bq,C=C,residual=(P+M)/2-A-C,disc=Bq*Bq-4*A*C,min_ratio=Bq*Bq/(4*A*C))); print({k_:round(float(v),6) for k_,v in out['quadratic'][-1].items()},flush=True)
for a in (.5,.9,.99):
  for g in (.05,.1,.2,.5,1,2):
    row=[]
    for U in (0,.02,.05,.1,.2,.3,.5):
        L,D,t=l(U,a,g); row.append(float(L*g*g/D)); out['scan'].append(dict(a=a,g=g,U=U,lam4=float(L),D=float(D),tail=float(t)))
    print(a,g,[round(z,6) for z in row],'%.0e'%t,flush=True)
json.dump(out,open(r'c_simple.json','w'),indent=1,default=float)
