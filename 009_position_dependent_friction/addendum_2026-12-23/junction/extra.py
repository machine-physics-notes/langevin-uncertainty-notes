import warnings; warnings.filterwarnings('ignore')
import json
from solver import conv
P=json.load(open('sources_fixed.json'))['J1']['central']; A,g=P['A'],P['g']
print('controls at the junction A,g: running-state centred basis')
for e in (0,.771):
    for i in (.3,.4,.6,1,2,5):
        r=conv(A,g,e,i*A,N=50,K=12,Nmax=500,Kmax=60); print('eps',e,'i',i,r['ok'],r['Q'])
print('high-bias coefficient (Q/2-1)F^2/(2 A eps), should ->1 if asymptotic formula holds for every g')
for g in (.05,.4,1,3,10):
    for A in (1.,10.):
        out=[]
        for F in (10,20,40,80,160):
            r=conv(A,g,-.9,F*g,N=30,K=8,tol=1e-9,Nmax=300,Kmax=60); out.append(None if not r['ok'] else round(float((r['Q']-1)*F*F/(-1.8*A)),4))
        print('g',g,'A',A,'F=10,20,40,80,160:',out)
