import time, sweep, sys; from vcell import cell
for al,w in ((1.,0),(1.,.01),(.1,0),(.1,.001),(3.,0),(3.,.01)):
    sweep.CELLW=max(1e-4,3*w); t=time.time(); C,fl,z=sweep.cert(al,.05,8,30,2); t1=time.time(); r=cell(C,al-w/2,al+w/2,.05,True); print(al,w,'float',fl,'arb',r['val'] if isinstance(r,dict) else r,'t',round(t1-t,1),round(time.time()-t1,1))
    if w==0 and isinstance(r,dict): print({k:(v.str(8) if hasattr(v,'str') else [q.str(6) for q in v]) for k,v in r.items()})
