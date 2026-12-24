import sys,json; sys.path.insert(0,r'.')
from c_red_opt import *
c=np.cos(x); out=dict(control=[[F,float(driven(c,1+0*x,F)[0])] for F in (.5,1,2)],reference=[1.28222,2.26086,8.358],rows=[])
print(out['control'])
for U in (.1,.3,1.):
  for al in (.9,-.9,0):
    row=[]
    for F in (.1,.3,1,2,3,4,6,8,12,20):
        q=driven(U*c,1+al*c,F)[0]; row.append((F,round(float(q),6)))
    out['rows'].append(dict(V='%g cos x'%U,gam='1+%g cos x'%al,q=row)); print(U,al,row,flush=True)
b=lambda k:np.exp(k*(c-1))
for U in (.3,1,2,3):
  for R in (10,100):
    g=1+R*b(10); g/=g.mean(); row=[(F,round(float(driven(U*b(10),g,F)[0]),6)) for F in (1,2,3,4,5,6,8,12)]
    out['rows'].append(dict(V='%g bump10'%U,gam='norm 1+%g bump10'%R,q=row)); print('bump',U,R,row,flush=True)
json.dump(out,open(r'c_red_driven.json','w'),indent=1)
