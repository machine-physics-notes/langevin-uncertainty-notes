from spec import *; import time,sys
out=open(r'run1.txt','w')
def P(*a):
    s=' '.join(map(str,a)); print(s); out.write(s+'\n'); out.flush()
def show(tag,V,G,g,f,grid,order=4):
    for N,K,c in grid:
        t=time.time(); th,res,p=cum(V,G,g,f,N,K,c,order)
        q=f*th[2]/th[1] if f else float('nan')
        P(f'{tag} N={N} K={K} c={c} <v>={th[1]:.7f} D={th[2]:.7f} lam4={th[4] if order>3 else 0:.6f} Q/2={q:.7f} res={res:.1e} {time.time()-t:.1f}s')
G=cos(.9,1); G0=cos(0,1); Gm=cos(-.9,1)
show('free',cos(0),G0,.7,1.3,[(30,6,0),(40,8,1)])
# overdamped check: D -> 1/(g I0(A)^2), g large ; driven overdamped <v> from Stratonovich formula below
from scipy.special import i0
for g in (10,20,40):
    show('overd',cos(1),G0,g,0,[(12,16,0)]); P('  exact od D=',1/(g*i0(1)**2))
gr=[(30,12,0),(50,16,0),(80,24,0)]
show('S1',cos(-.43),G,1,0,gr); show('S1 const',cos(-.43),G0,1,0,gr[1:]); show('S7 flip',cos(-.43),Gm,1,0,gr[1:])
gr=[(60,20,0),(90,28,0),(60,20,4),(80,28,3)]
show('S2',cos(1),G,.4,1.6,gr); show('S2const',cos(1),G0,.4,1.6,gr[1:3])
show('S3a',cos(1),G,.2,1.0,[(90,28,0),(120,40,0),(70,28,4)]); show('S3b',cos(1),G,.8,3.2,gr)
show('S4',cos(0),G,.4,1.6,gr)
P('S7 scan lam4: rows A(V=-A cos), g; gam amp b')
for b in (.9,.6,.3,-.3,-.9):
  for g in (.3,.5,1,2,4):
    P(b,g,[f'{A}:{cum(cos(-A),cos(b,1),g,0,60,18)[0][4]:.5f}' for A in (.05,.1,.2,.43,.7,1,1.5)])
