from spec import *
exec(compile(open('k7b.py').read().split("from scipy.special import i0")[0],'a','exec'))
for u,M,N in ((3.,81,120),(3.,101,160)):
    print('K2 mirrored Q/2',Q2(cosV(2.09063,.41275),vm(.75589,2.85666,-.89376),2.33784,u,M,N)[0])
# the averaged g->0 limit WITH trapped part, checked by the full solver on a mild case
A=2.;k=2.
for F in (2.5,3.5,5.):
    a=averaged(lambda x:A*np.cos(x),vm(1.,k,0.),F);l=law(lambda x:A*np.cos(x),vm(1.,k,0.),F)[1]
    print(f'mild F={F} law={l:.4f} averaged Q/2={a["Q2"]:.4f} parts={np.round(a["Dparts"],4)} Ptrap={a["Ptrap"]:.2e} v={a["vb"]:.4f}')
    for g in (.1,.03,.01):
        for M,N in ((31,200),(41,300)):
            q=Q2(lambda x:-A*np.sin(x),vm(g,k,0.),g*F,0.,M,N);print(f'   full g={g} M={M} N={N} v={q[1]:.4f} Q/2={q[0]:.4f}',flush=True)
# scaling of the K7 law's error with the spread, large-A decay of the K8 law
from k8 import laws
for A in (1e2,1e4,1e6,1e8): 
    u,v,L,Lc=laws(A,.716,1.);print('law c=1 f=.716 A',A,'Q/2',L,'Q/2*(ln A)^2',L*np.log(A)**2)
