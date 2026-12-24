from spec import *; import scipy.linalg as la
from scipy.special import iv
out=open('run2.txt','w')
def P(*a):
    s=' '.join(map(str,a)); print(s); out.write(s+'\n'); out.flush()
G=cos(.9,1)
for N,K in ((80,24),(120,30),(140,40)): P('S1 conv',N,K,cum(cos(-.43),G,1,0,N,K)[0])
for N,K in ((60,18),(100,30)): P('b=.3,A=.1,g=1',N,K,cum(cos(-.1),cos(.3,1),1,0,N,K)[0][4], 'b=.9,A=.43,g=2',cum(cos(-.43),G,2,0,N,K)[0][4],'b=.9 A=.2 g=.5',cum(cos(-.2),G,.5,0,N,K)[0][4],'b=.6 A=.2 g=1',cum(cos(-.2),cos(.6,1),1,0,N,K)[0][4])
P('S7 b-derivative of lam4 at b=0, g=1 (central, h=.01)',[(A,(cum(cos(-A),cos(.01,1),1,0,60,18)[0][4]-cum(cos(-A),cos(-.01,1),1,0,60,18)[0][4])/.02) for A in (0,.02,.05,.1,.2,.43,1)])
P('S1 params, lam4 vs b',[(b,round(cum(cos(-.43),cos(b,1),1,0,70,22)[0][4],5)) for b in (-.9,-.5,-.1,0,.1,.3,.5,.7,.8,.9,.95)])
P('Lam4 neighbourhood of S1 A',[(A,round(cum(cos(-A),G,1,0,90,26)[0][4],5)) for A in (.25,.3,.35,.4,.45,.5,.55,.6)])
# S5 i
for b in (0,.5,.9,-.7):
    th,res,p=cum(cos(-.43),cos(b,1),1,0,50,16); p=p.reshape(50,33)
    P('S5i b',b,'max |n>=1 comps|',abs(p[1:]).max(),'<cos x>',p[0,17].real,'Boltz',iv(1,.43)/iv(0,.43),'<cos2x>',p[0,18].real,iv(2,.43)/iv(0,.43))
# S5 iii dense eig
def top(k,N,K,c,V=cos(1),GG=G,g=.4,f=1.6):
    L,v=ops(N,K,V,GG,g,f,c); w=la.eigvals((L+k*v).toarray()); return w[np.argmax(w.real)]
for N,K in ((30,10),(40,14)):
  for k in (-.8,-.6,-.4,-.2,.1,.3):
    P('S5iii',N,K,'k',k,top(k,N,K,1.),'theta(-f-k)',top(-1.6-k,N,K,1.))
  P('theta(-f)',top(-1.6,N,K,1.))
# S5 ii: entropy production from irreversible current: heat to bath = <g gam (v^2-1)>
for g,f in ((.4,1.6),(.2,1.)):
    N,K=80,28; th,res,p=cum(cos(1),G,g,f,N,K,0.); p=p.reshape(N,2*K+1)
    # <gam (v^2-1)> = sqrt2 <gam h2>
    e=g*np.sqrt(2)*(p[2,K]+.45*p[2,K+1]+.45*p[2,K-1]).real; P('S5ii heat rate',e,'f<v>',f*th[1])
# S4 scan V=0
best=[]
for b in (.3,.6,.9,.99):
  for g in (.02,.05,.1,.2,.4,.8,1.6,3):
    row=[]
    for u in (.5,1,2,4,6):
      th=cum(cos(0),cos(b,1),g,g*u,70,24,min(u,4)*.8,2)[0]; q=u*g*th[2]/th[1]; row.append(round(q,6)); best.append((q,b,g,u))
    P('V=0 b',b,'g',g,'F=.5,1,2,4,6:',row)
P('min Q/2 for V=0',min(best))
