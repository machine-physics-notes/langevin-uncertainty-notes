# True (ergodic) steady state incl. locked <-> running switching: same Q_J, eps, i as J1, smaller A (hotter/smaller junction), wide basis
import json,warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ProcessPoolExecutor
from solver import conv
P=json.load(open('sources_fixed.json'))['J1']['central']; QJ=P['Q_J']; e=P['eps']
def job(a):
    A,i=a; g=A**.5/QJ; F=i*A/g; b=None
    for c,s in ((.5,1.5),(.5,2.),(.6,1.5),(.4,2.),(.5,3.)):
        r=conv(A,g,e,i*A,u=c*F,s=s,N=60,K=12,tol=1e-4,Nmax=700,Kmax=60)
        if r['ok'] and r['D']>0 and r['v']>0: b=(r,c,s);break
    return A,i,F,None if b is None else (float(b[0]['v']/F),float(b[0]['Q']),b[0]['N'],b[0]['K'],b[1],b[2],float(b[0]['err']))
if __name__=='__main__':
    jobs=[(A,i) for i in (.3,.4,.5,.6,.7,.8,.9) for A in (1,2,3,4,6,8,10,13,17,22)]
    with ProcessPoolExecutor(4) as ex:
        R=[]
        for r in ex.map(job,jobs): print('A',r[0],'i',r[1],'F %.2f'%r[2],r[3],flush=True); R.append(r)
    json.dump(R,open('ergodic.json','w'))
