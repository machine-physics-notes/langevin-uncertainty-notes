import sys; sys.path.insert(0,r'.')
from reduced import *
n=600; x=(np.arange(n)+.5)*L/n
bump=lambda k:np.exp(k*(np.cos(x-np.pi)-1))
print('V=U*bump(kV), gam=1+R*bump(kg) : Lam4/Lam2^3 (run, trap)')
for kV in (1,10,60):
  for kg in (3,30,100):
    for U in (.05,.2,.5,1,2,4):
      o=[]
      for R in (0,3,10,30,100,1000):
        a=lam_quad(U*bump(kV),1+R*bump(kg),nE=500,nt=80); o.append('%8.4f(%7.3f)'%(a[1]/a[0]**3,a[2]/a[0]**3))
      print(kV,kg,U,*o,flush=True)
