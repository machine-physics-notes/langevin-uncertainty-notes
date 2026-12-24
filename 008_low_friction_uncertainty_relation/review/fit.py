import re,numpy as np
R={}
for l in open("out_full.txt"):
    m=re.match(r"g (\S+) \d+ \d+ gD (\S+) g3lam4 (\S+) .*v/F (\S+) Q/2 (\S+)",l)
    if m: R[float(m[1])]=[float(m[i]) for i in (2,3,4,5)]
g=np.array(sorted(R)); Y=np.array([R[x] for x in g])
for j,(n,lim) in enumerate((("gD",.128850),("g3lam4",.140070),("v/F",.152009),("Q/2",2.2608))):
    print(n,"local exponent of (y-claimed limit):",np.round(np.diff(np.log(abs(Y[:,j]-lim)))/np.diff(np.log(g)),3))
    for K in (3,4,5): 
        A=np.vander(np.sqrt(g[:K+1]),K,increasing=True); s=np.linalg.lstsq(A,Y[:K+1,j],rcond=None)[0]; print("   free fit in sqrt g,",K,"terms, limit %.5f slope %.4f"%(s[0],s[1]),"claimed",lim)
