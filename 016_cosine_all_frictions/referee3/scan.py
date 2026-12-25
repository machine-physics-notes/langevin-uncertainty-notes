from sol import *; from red import *; import time
print('convergence B2 g=.01'); 
for nx,K in ((61,1200),(81,1000),(101,800)):
    t=time.time(); S=Sol(Pot([(.12,.2),(.3,-.1)]),.01,nx,K); D,l=S.run(); print(nx,K,.01*D,1e-6*l,'%.1fs'%(time.time()-t),flush=True)
for c in (.4,.7,1.,1.4,2.):
    ab=[(.12*c,.2*c),(.3*c,-.1*c)]; r=Red(Pot(ab)); S=Sol(Pot(ab),.01,81,1000); D,l=S.run()
    print('scale',c,'wells',len(r.edges),'Lam %.4f Lam4 %.4f eta*(0) %.5f eta(.01) %.5f guess g0 %.5f gmaxQ0 %.4f'%(r.Lam,r.Lam4,r.eta(0),.01*D-r.Lam,.01*(r.eta(0)/(.01*D-r.Lam))**2,np.sqrt(2*r.Lam4)/L),flush=True)
