import sys; from fam import *
for al,g in ((.1,.05),(.1,.02),(.1,.01),(.15,.05),(.2,.05),(.1,.1),(.1,.3),(.05,.02)):
    o=Fam(al,g,12,60); e=o.e1; q=o.v+o.A@e/g; m1=14; No=len(o.no); o1=(q.reshape(No,m1)/o.no[:,None]).ravel(); G=sp.kron(sp.eye(No),o.Gc); Ge=sp.kron(sp.eye(30),o.Gs)
    X=(o.vE-o.Eb*o.v)@(G@o1); no=o1@(G@o1); ne=e@(Ge@e); e2=e.reshape(30,12).copy(); e2[0]=0        # v e: cos/sin parity -> compute |v e|_* with sine Gram
    b=np.zeros((No,12)); 
    for i in range(30):
        n=2*i; b[i]+=np.sqrt(n+1)*e2[i]; 
        if i: b[i-1]+=np.sqrt(n)*e2[i]
    ls=sum((b[i]@o.Gs@b[i])/o.no[i] for i in range(No)); L=o.Lup
    print('al',al,'g',g,'Lam2 %.4f |o1|2 %.4f <vo1,E> %.4f |e1|2 %.4f vpe1 %.4f | Lemma A (chi=aE) %.4f'%(L,no,X,ne,ls,X*X-ls+L*(ne-no)))
