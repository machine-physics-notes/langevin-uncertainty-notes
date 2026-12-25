import json,sys
R=[json.loads(l) for l in open('../asym_A.jsonl')]
print(len(R),'G0',{r['G0'] for r in R},'J',{(r['K'],r['N'],r['J'],r['JA']) for r in R})
iv=sorted((r['A']-r['al'],r['A']+r['al'],r['minlo'],r['lo'],r['hi']) for r in R); e=.1; ok=True
print('first',iv[0][:2],'last',iv[-1][:2],'minlo',min(i[2] for i in iv))
for a,b,m,lo,hi in iv:
    if a>e: print('GAP',e,a); ok=False
    if not m>0: print('nonpos')
    e=max(e,b)
print('end',e,'>=3',e>=3,ok)
