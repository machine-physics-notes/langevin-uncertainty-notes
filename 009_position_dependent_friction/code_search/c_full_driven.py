import sys,json; sys.path.insert(0,r'.')
from solver2 import *
out=[]
for U in (.3,1.):
  for g in (.05,.1,.2,.4,.8,1.5,3.):
    row=[]
    for F in (3,4,5,6,8,12):
      q=[]
      for al in (.9,0.):
        J,D,t=driven2({1:(U,0.)},{0:(g,0.),1:(g*al,0.)},g*F,16,70 if g>.1 else 130,F*.95); q.append((float(g*F*D/J),float(t)))
      row.append((F,round(q[0][0],5),round(q[1][0],5),'%.0e'%max(q[0][1],q[1][1])))
      out.append(dict(U=U,g=g,F=F,q_gam_1p9cos=q[0][0],q_const=q[1][0],tail=max(q[0][1],q[1][1])))
    print(U,g,row,flush=True)
json.dump(out,open(r'c_full_driven.json','w'),indent=1)
