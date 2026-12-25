"""recorded middle cells against own solver at the four corners; centre value against own value; some cells certified again"""
import json,os,sys,time,random; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,'..')); os.environ['THOMAS']='1'
from solver import solve
from family import certify
R=[json.loads(l) for f in ('fam_1.jsonl','fam_2.jsonl') for l in open(os.path.join(H,'..',f)) if l.endswith('\n')]; R=[r for r in R if 'gc' in r]; print(len(R)); random.seed(int(sys.argv[1])); t0=time.time(); worst=0; k=0; same=0; c=0
mode=sys.argv[2]; S=[r for r in R if r['ga']>.2]; S=random.sample(S,60) if mode=='r' else sorted(R,key=lambda r:r['minlo']*r['ga']**3)[:3]
for r in S:
    if time.time()-t0>85: break
    A,al,g=r['A'],r['al'],r['gc']; N=int(60+45/r['ga']**1.0); M=int(16+4/r['ga']**.5)
    T=[solve(a,x,M,int(60+45/x))[1]/x**3 for a in (A-al,A+al) for x in (r['ga'],r['gb'])]; cv=solve(A,g,M,int(60+45/g))[1]; q=r['minlo']/min(T); worst=max(worst,q); k+=1
    if abs(cv/r['g3l4']-1)>1e-6: print('CENTRE DIFFERS',A,g,cv,r['g3l4'])
    if r['sec']<9 and c<8: s=certify(A,al,g,.24,r['K'],r['N'],r['J'],r['JA'],verbose=False); c+=1; same+=abs(s['minlo']-r['minlo'])<=1e-9*abs(r['minlo'])
    if k<=4: print('  small: A %.4f g %.4f minlo g^3 %.6f minlo/corner truth %.3f'%(A,g,r['minlo']*r['ga']**3,q))
print('cells',k,'largest minlo/min corner truth %.4f'%worst,'recertified',c,'same',same)
