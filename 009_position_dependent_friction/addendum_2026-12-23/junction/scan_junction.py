import json,warnings,sys
warnings.filterwarnings('ignore')
from concurrent.futures import ProcessPoolExecutor
from solver import conv,solve
J=json.load(open('sources_fixed.json'))['J1']
I=[.05,.1,.15,.2,.25,.3,.35,.4,.5,.6,.7,.8,.9,1.0,1.1,1.25,1.5,1.75,2,2.5,3,3.5,4,4.5,5]
def job(a):
    lab,P,i=a; A,g,e=P['A'],P['g'],P['eps']; f=i*A; F=f/g; best=None
    # centres/widths: running-state centre (narrow), then wide bases that also cover the locked state
    for u,s in ((None,1.),(None,1.5),(F/2,max(1.5,F/7)),(F/2,max(2.,F/5))):
        try: r=conv(A,g,e,f,u=u,s=s,N=50,K=12,Nmax=500,Kmax=48)
        except Exception as x: r=dict(ok=False,err=str(x)[:60],Q=None,v=None,D=None)
        r.update(u=u,s=s)
        if r['ok'] and r['D']>0 and r['v']>0: best=r;break
        best=r
    if not (best['ok'] and best['D']>0): best.update(ok=False,Q=None)
    d=dict(case=lab,i=i,F=F,**{k:(float(x) if hasattr(x,'dtype') else x) for k,x in best.items()}); 
    if d['ok']: d['V_uV']=d['v']*P['volt_unit_V']*1e6
    return d
if __name__=='__main__':
    C={'central':J['central'],**J['variants']}
    cases=sys.argv[1].split(',')
    jobs=[(c,C[c],i) for c in cases for i in I]
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(job,jobs))
    json.dump(R,open(f'scan_{sys.argv[2]}.json','w'),indent=0)
    for r in R: print(r['case'],r['i'],f"F={r['F']:.2f}",'ok' if r['ok'] else 'UNRESOLVED',r.get('v'),r['Q'],r.get('V_uV'),'N',r.get('N'),'K',r.get('K'),'err',r['err'])
