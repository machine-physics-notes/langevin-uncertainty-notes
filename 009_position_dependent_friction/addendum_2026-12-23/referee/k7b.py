import k7, numpy as np
src=open('k7.py').read()
# stable K: from the top above the maximum of q, from the bottom (starting with the trapped+minus flux) below it
src=src.replace("K=np.concatenate([np.cumsum(c[::-1])[::-1],[0]]); return K,","K=np.concatenate([np.cumsum(c[::-1])[::-1],[0]]); K=fix(K,c,q,sg); return K,")
src=src.replace("    Kp,Dp=br(qp,1);Km,Dm=br(qm,-1)\n","")
src=src.replace("    gD=(Dp+Dm+Dt)/Z","""    # chi: L chi=-(v-vb); K_total(Vm) running = m[-1]
    def fix(K,c,q,sg):
        if sg<0: return K
        i=int(np.argmax(q)); b=np.concatenate([[0],np.cumsum(c)]); K0=m[-1]-Km[0]; K2=K.copy(); K2[:i]=(K0-b)[:i]; return K2
    Km,Dm=br(qm,-1);Kp,Dp=br(qp,1)
    gD=(Dp+Dm+Dt)/Z""")
src=src.split("if __name__")[0]
exec(compile(src,'k7fixed','exec'))
from scipy.special import i0
A=8.;k=5.;V=lambda x:A*np.cos(x);gam=lambda x:np.exp(k*np.cos(x))/i0(k)
for F in (6.,8.,10.,12.,14.,20.,28.):
    E,l,sd=law(V,gam,F);a=averaged(V,gam,F);b=averaged(V,gam,F,12000)
    print(f'F={F} sdE/(E*-Vm)={sd/(E-A):.3f} law={l:.5f} averaged running part={a["Dparts"][0]:.5f} ({b["Dparts"][0]:.5f}) trapped part={a["Dparts"][2]:.3g} Ptrap={a["Ptrap"]:.1e}',flush=True)
dV=lambda x:-A*np.sin(x)
for g,F,u,cs in ((.1,20.,20.5,((41,100),(41,160))),(.02,20.,20.5,((41,200),(41,300))),(.1,14.,14.5,((41,100),(41,160))),(.1,8.,8.5,((41,150),(51,220))),(.1,8.,0.,((41,200),(51,300))),(.1,10.,0.,((41,250),(51,350),(51,450)))):
    for M,N in cs:
        q,vb,D,e=Q2(dV,lambda x:g*gam(x),g*F,u,M,N)
        print(f'full g={g} F={F} u={u} M={M} N={N} v={vb:.6f} Q/2={q:.6f} sv={e["sv"]}',flush=True)
