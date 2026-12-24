import json,sys,warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ProcessPoolExecutor
from solver import conv
AS=[.3,1,3,10,30]; GS=[.05,.1,.2,.4,.7,1,1.5,2,3]; RS=[1.5,2,2.5,3,3.5,4,5,6,8,12,20,40]
def cell(a):
    A,g,e=a; pts=[]; un=[]
    for r in RS:
        F=r*max(A,.3)**.5; f=F*g
        try: q=conv(A,g,e,f,N=36,K=8,tol=1e-5,Nmax=260,Kmax=42)
        except Exception: q=dict(ok=False)
        if q['ok'] and q['D']>0 and q['v']>0: pts.append((float(q['Q']),r,F,f/A))
        else: un.append(r)
    pts.sort(); full=None
    for p in pts[:4]:        # wide second basis must agree => true steady state, not only the running branch
        for c,s in ((.6,1.5),(.5,1.5),(.5,2.)):
            q=conv(A,g,e,p[2]*g,u=c*p[2],s=s,N=60,K=12,tol=1e-4,Nmax=460,Kmax=42)
            if q['ok'] and q['D']>0 and abs(q['Q']-p[0])<5e-4: full=p;break
        if full: break
    return dict(A=A,g=g,eps=e,QJ=A**.5/g,min_centred=pts[0] if pts else None,min_full_confirmed=full,unresolved_ratio=un,highbias_coef=2*A*e+e*e*g*g/2)
if __name__=='__main__':
    e=float(sys.argv[1]); jobs=[(A,g,e) for A in AS for g in GS]; R=[]
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(cell,jobs):
            R.append(r); m,c=r['min_centred'],r['min_full_confirmed']
            print('eps',e,'A',r['A'],'g',r['g'],'QJ %.2f'%r['QJ'],'min(centred)',m and '%.4f @I/Ic=%.3g'%(m[0],m[3]),'| confirmed full',c and '%.4f @I/Ic=%.3g'%(c[0],c[3]),'| hi-bias coef %.2f'%r['highbias_coef'],'unres',r['unresolved_ratio'],flush=True)
            json.dump(R,open(f'map_eps{abs(e)}.json','w'),indent=0)
