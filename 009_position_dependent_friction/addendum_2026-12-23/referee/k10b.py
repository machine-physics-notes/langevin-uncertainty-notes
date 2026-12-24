from k10 import go
for A0 in (40.,1000.,1e5):
    c=4.;u=20.;f=c*(2*u-c)/(4*3.141592653589793);A=16*A0
    import numpy as np
    w=.9*2*np.arcsin(f/A)
    for nst,sd in ((150,7),(300,7*10**6)): go(A,w,c,f,8000,400,nst,seed=sd,tag='trap-free, u=20')
