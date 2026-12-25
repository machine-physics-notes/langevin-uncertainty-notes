import json,os,random,time
from vcell_path import H0
from vcell import cell
t=time.time(); random.seed(5); L=[json.loads(l) for f in ('s_a','s_b','s_c','s_d','s_e','u_a','u_b','u_c','u_d') for l in open(os.path.join(H0,'..','low1','family',f+'.jsonl'))]; print('all stored',len(L)); n=0; mx=0
for C in random.sample(L,40):
    if time.time()-t>75: break
    x=float(cell(C,C['lo'],C['hi'],C['g1']).lower()); mx=max(mx,abs(x-C['bound'])); n+=1
print('re-evaluated',n,'largest difference from the stored bound',mx)
