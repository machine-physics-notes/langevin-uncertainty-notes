from spec import *
def run(name, A,g,eps,f,combos,dV=None):
    for u,M,N in combos:
        q,vb,D,e=Q2(lambda x:A*np.sin(x),lambda x:g*(1+eps*np.cos(x)),f,u,M,N)
        print(f"{name} A={A} g={g} eps={eps} f={f:.5f} u={u:.3f} M={M} N={N} <v>={vb:.7f} D={D:.7f} Q/2={q:.8f} tail={e['tail']:.1e}",flush=True)
    return q
A,g=51.85899,.9933142
for eps in (-.771,0.):
  for r in (1.,.5,.4):
    f=r*A; run('K5',A,g,eps,f,[(f/g,41,40),(f/g,61,80),(f/g,81,120),(f/g-1,81,100)])
print('K6: claimed coefficient 2A eps + eps^2 g^2/2')
for A,g,eps in ((1,.4,-.9),(2,1,-.5),(.5,2,-1.),(3,1.5,.7),(2,1,0.)):
  c=2*A*eps+eps**2*g**2/2
  for F in (10,20,40,80):
    q=[Q2(lambda x:A*np.sin(x),lambda x:g*(1+eps*np.cos(x)),g*F,F,M,N)[0] for M,N in ((21,24),(31,40))]
    print(f"K6 A={A} g={g} eps={eps} F={F}: (Q/2-1)F^2 = {(q[0]-1)*F*F:.6f}, {(q[1]-1)*F*F:.6f}  claim {c:.6f}",flush=True)
