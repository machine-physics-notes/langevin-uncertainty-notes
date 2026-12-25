"""The floats 0.1 and 0.2 lie a hair above 1/10 and 1/5. Certify small cells that contain the exact numbers. Also a tamper test."""
if not __debug__: raise SystemExit('do not use python -O: the side conditions are assertions')
import json; from fractions import Fraction as Fr; from vcell import cell
for f,x in (('s_a.jsonl',Fr(1,10)),('u_a.jsonl',Fr(1,5))):
    C=json.loads(open(f).readline()); lo,hi=C['lo']-1e-5,C['lo']+1e-5; assert Fr(lo)<x<Fr(hi); v=cell(C,lo,hi,C['g1']); print(f,'cell [%r, %r] contains'%(lo,hi),x,' g1',C['g1'],' bound',v.str(6),' positive',bool(v>0)); assert v is not None and v>0
C=json.loads(open('s_c.jsonl').readline()); C['e']=[[-z for z in r] for r in C['e']]; print('tampered certificate (sign of e~ flipped):',cell(C,C['lo'],C['hi'],C['g1']))
