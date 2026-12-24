import numpy as np
from full import solve
C=([1],[0]); T=([.5,0,.5],[0,0,.2])
print("converged g=.0125"); 
for M,N in ((72,900),(72,1300)):
    a,_=solve(*C,.0125,0.,M,N); b,_=solve(*C,.0125,.0125,M,N,2); print(M,N,"gD %.7f g3lam4 %.7f Q/2(F=1) %.7f"%(.0125*a[1],.0125**3*a[3],.0125*b[1]/b[0]),flush=True)
print("large drive, cos (K7)")
for g,M,N in ((.05,32,400),(.0125,56,800)):
    for F in (.5,2,3,4,5,6,8):
        b,t=solve(*C,g,g*F,M,N,2); print("g",g,"F",F,"v/F %.6f Q/2 %.6f"%(b[0]/F,g*F*b[1]/b[0]),"tail %.0e"%t,flush=True)
print("second potential")
for g,M,N in ((.05,48,300),(.025,60,400),(.0125,80,600),(.00625,90,900)):
    a,_=solve(*T,g,0.,M,N); b,_=solve(*T,g,g,M,N,2); print("g",g,"gD %.6f g3lam4 %.6f Q/2(F=1) %.6f"%(g*a[1],g**3*a[3],g*b[1]/b[0]),flush=True)
