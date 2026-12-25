import sys; from sol import *; from red import *; from chk import P; import time
nm=sys.argv[1]; r=Red(Pot(P[nm]))
print(nm,'Lam %.6f Lam4 %.6f |F| %.4f dW %.4f kap2 %.4f eta*(0) %.6f'%(r.Lam,r.Lam4,r.F2**.5,r.dW,r.kap2,r.eta(0)))
for a in sys.argv[2:]:
    g,nx,K=a.split(','); g=float(g); t=time.time(); S=Sol(Pot(P[nm]),g,int(nx),int(K)); D,l=S.run(); eta=g*D-r.Lam; q=r.eta(g)
    fin=r.Lam4-g*g*L*L/2-r.alpha*eta-2*r.beta*eta**.5
    print('g %.6f nx %s K %s tail %.0e %.0e gD %.6f eta %.6f eta* %.6f %s | true g3l4 %.6f bound %.6f  (%.0fs)'%(g,nx,K,*S.tail,g*D,eta,q,'HYPOTHESIS HOLDS' if eta<q else 'fails',g**3*l,fin,time.time()-t),flush=True)
    del S
