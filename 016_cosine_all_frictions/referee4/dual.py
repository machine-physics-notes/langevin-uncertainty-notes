"""F5: does the enclosure over the cell contain my own values at both ends, and is every dual ball right? Then negative controls."""
import json, os, sys, copy, numpy as np
from ownF import F, H0
from vcell import cell
def load(f,i):
    L=[json.loads(z) for z in open(os.path.join(H0,'..','low1','family',f)) if z.endswith('\n')]
    if i<0: i=min(range(len(L)),key=lambda j:L[j]['bound'])
    return L[i],i
for f,i in (('s_a.jsonl',-1),('s_b.jsonl',30),('s_c.jsonl',0),('s_d.jsonl',-1),('u_d.jsonl',-1)):
    C,i=load(f,i); lo,hi=C['lo'],C['hi']; R=cell(C,lo,hi,C['g1'],True); d=R['dual']; bad=[]; h=(hi-lo)*.02
    for A in (lo,(3*lo+hi)/4,hi):
        o=F(C,A); o1=F(C,A+h); o2=F(C,A-h)
        for k in ('val','L','u2','u2H','De','p2','vp','l','pp','r2','c3','co','ce','s','nom2','N00','N01','N11','Dch'):
            z=o[k]; dz=(o1[k]-o2[k])/2/h; v0,v1=d[k][0],d[k][1]; tol=1e-8; e1=2e-6*(1+abs(dz))
            if not (float(v0.lower())-tol<=z<=float(v0.upper())+tol): bad.append((k,'value',A,z,str(v0)))
            if not (float(v1.lower())-e1<=dz<=float(v1.upper())+e1): bad.append((k,'deriv',A,dz,str(v1)))
        if A==lo: a=o['val']
    print(f,i,'[%.5f,%.5f]'%(lo,hi),'cell bound now %.7f stored %.7f'%(float(R['val'].lower()),C['bound']),'own F at ends %.6f %.6f'%(a,o['val']),'d ball',d['val'][1].str(4),'violations',bad,flush=True)
