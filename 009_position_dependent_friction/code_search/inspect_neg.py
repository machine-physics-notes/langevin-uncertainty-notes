import sys,json,glob; sys.path.insert(0,r'.')
from search import *
for fn in sys.argv[1:]:
    o=json.load(open(fn)); print(fn[-30:],o['best_converged']['table'],o['best'],o['n_negative'])
    for e in o.get('negative_examples',[])[:3]:
        q=np.array(e[7:]); V,G=make(q,o['mode']); print('  neg ex D,lam4,tail,range,Vp2,gstd',e[1:7]); 
        for Nx,N in ((81,200),(121,300),(171,450),(251,450),(251,700)): print('   ',Nx,N,solve(V,o['g'],Nx,N,G),flush=True)
        g_=G(XF); print('   gam min max',g_.min(),g_.max(),'x',list(q))
