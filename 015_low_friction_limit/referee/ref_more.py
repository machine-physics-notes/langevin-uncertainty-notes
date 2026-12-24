import sys, ref_full as f
if sys.argv[1]=='par':
    for name in ('lop2','lop1','cos'):
        for F in (.02,.05,.1,.2):
            r=[]
            for s in (1,-1):
                T,_=f.series(name,.3,s*F,24,120); G=s*F; r.append((T[2]/G,(G*T[1]-T[0])/G**3))
            print(name,'g .3 |F|',F,'T3/F at +F,-F: %.7f %.7f'%(r[0][0],r[1][0]),' b at +F,-F: %.7f %.7f'%(r[0][1],r[1][1]),' (T3-2b(F)F)/F^3: %.4f'%((r[0][0]-2*r[0][1])/F**2),flush=True)
        print(name,'T4(F=0)',f.series(name,.3,0.,24,120)[0][3])
else:
    g,K,N=float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
    for F in (0.,1.):
        T,_=f.series(sys.argv[1],g,F,K,N); print(sys.argv[1],g,F,K,N,*['%.6f'%x for x in T],flush=True)
