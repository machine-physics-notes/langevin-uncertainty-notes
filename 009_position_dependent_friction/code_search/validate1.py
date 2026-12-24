import sys,time,json; sys.path.insert(0,r'.')
from solver1 import *
c=np.cos; out=[]
def rec(name,Vf,g,Nx,N,ref,gamf=None):
    t=time.time(); D,l,tl=solve(Vf,g,Nx,N,gamf); dt=time.time()-t
    row=dict(case=name,g=g,Nx=Nx,N=N,D=float(D),lam4=float(l),gD=float(g*D),g3lam4=float(g**3*l),tail=float(tl),sec=round(dt,2),reference=ref); out.append(row); print(row,flush=True)
f0=lambda x:0*x
for g in (0.1,1,5): rec('free',f0,g,31,20,'D=1/g lam4=0')
rec('cos',c,1,41,30,'lam4=1.21124'); rec('cos',c,1,61,60,'lam4=1.21124')
rec('cos,gam=const 0.5 at g=2',c,2,61,60,'lam4=1.21124',lambda x:0*x+.5)
rec('cos',c,.1,81,120,'gD=.2214118 g3lam4=.2655515'); rec('cos',c,.1,121,240,'same')
rec('cos',c,.0125,121,500,'gD=.1584002 g3lam4=.1787070'); rec('cos',c,.0125,201,1000,'same')
rec('cos',c,50,41,12,'gD->.21492'); rec('cos',c,300,41,12,'gD->.21492')
rec('0.05cos (lam4/D/V0^2 weak?)',lambda x:.05*c(x),1,31,30,'')
json.dump(out,open(r'validation1.json','w'),indent=1)
