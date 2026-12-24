import json,numpy as np,sys; sys.path.insert(0,r'.')
from solver2 import driven2
P=r'c_local.json'; L=json.load(open(P)); n=512; x=2*np.pi*np.arange(n)/n
for o in L:
    q,g=o['x'],o['g']
    if g not in (.5,1.,2.): continue
    gm=np.exp(sum(q[3+i]*np.cos((i+1)*x) for i in range(3))); gm=g*gm/gm.mean(); F=np.fft.rfft(gm)/n
    Gd={0:(F[0].real,0.)}; Gd.update({m:(2*F[m].real,0.) for m in range(1,16) if abs(F[m])>1e-10}); V={i+1:(q[i],0.) for i in range(3)}
    r=[]
    for M,N in ((22,60),(28,90)):
        e=[]
        for f in (.05*g,.025*g):
            J,D,t=driven2(V,Gd,f,M,N); e.append((f*D/J-1)*D/f**2)
        r.append([M,N,float((4*e[1]-e[0])/3),float(f*D/J)])
    o['solver2_finite_force_extrapolated']=r; print(g,'solver1',o['conv']['lam4'],o['conv']['D'],'solver2',r,flush=True)
json.dump(L,open(P,'w'),indent=1)
