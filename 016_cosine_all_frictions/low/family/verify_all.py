"""Rigorous re-verification of a cover. usage verify_all.py lo hi g1 file1.jsonl [file2 ...]
Every cell is evaluated again in ball arithmetic (vcell.cell, higher precision); then the cells kept must cover [lo,hi] without gaps. Exact floats, no tolerance."""
import sys, json, hashlib, time
from flint import ctx
import vcell; from multiprocessing import Pool
if not __debug__: raise SystemExit('do not use python -O: the side conditions are assertions')
NP=int(__import__('os').environ.get('NP','3'))
def one(C):
    ctx.prec=100; ctx.cap=2; v=vcell.cell(C,C['lo'],C['hi'],C['g1']); return (C['lo'],C['hi'],C['g1'],float(v.lower()) if v is not None and v>0 else None,C['bound'])
if __name__=='__main__':
    lo,hi,g1=map(float,sys.argv[1:4]); t=time.time(); L=[json.loads(l) for f in sys.argv[4:] for l in open(f)]; L=[C for C in L if C['g1']>=g1 and C['hi']>lo and C['lo']<hi]
    with Pool(NP) as p: R=p.map(one,L,chunksize=2)
    bad=[r for r in R if r[3] is None]; R=sorted(r for r in R if r[3] is not None); x=lo; mn=(9,)
    for r in R:
        if r[0]<=x<r[1]: x=r[1]; mn=min(mn,(r[3],r[0],r[1]))
    print('g1 =',g1,' cells',len(L),' failed',len(bad),' covered from',lo,'to',x,' COMPLETE' if x>=hi else ' GAP',' smallest lower bound of g^3 l4: %.6g on [%.5f, %.5f]'%mn,' files',{f:hashlib.sha256(open(f,'rb').read()).hexdigest()[:12] for f in ['vcell.py']+sys.argv[4:]},round(time.time()-t),'s')
