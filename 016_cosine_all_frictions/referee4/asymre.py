"""rerun recorded asym cells with the present asym.py and compare; also the truth at g = 4.9 and 12"""
import json,os,sys,time; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..'))
from asym import certify; from solver import solve
L=[json.loads(l) for l in open(os.path.join(H,'..','asym_A.jsonl'))]; t0=time.time(); n=0; mx=0
for q in range(int(sys.argv[1]),len(L),int(sys.argv[2])):
    r=L[q]; s=certify(r['A'],r['al'],r['G0'],r['K'],r['N'],r['J'],r['JA'],verbose=False); d=s['minlo']-r['minlo']; mx=max(mx,abs(d)); n+=1
    if n%4==1:
        T=[solve(A,g,14,40)[1]/g**2 for A in (r['A']-r['al'],r['A']+r['al']) for g in (4.9,12)]; print(q,'A %.4f al %.4f minlo %.6f now %.6f  truth g l4 at ends, g=4.9/12: %s ok %s'%(r['A'],r['al'],r['minlo'],s['minlo'],[round(x,6) for x in T],min(T)>s['minlo']),round(time.time()-t0),flush=True)
    if time.time()-t0>95: break
print('rerun',n,'largest change',mx,'last index',q)
