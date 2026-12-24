from spec import *
o=open('run4.txt','w')
for c,N,K in ((0,90,28),(4,60,20)):
    th,_,p=cum(cos(0),cos(.9,1),.4,1.6,N,K,c); p=p.reshape(N,2*K+1); z=1+.9*p[0,K+1].real
    s=f'S4 exact identity (V=0): <v>=f/g, D=<gam>/g: <gam>={z:.7f} <gam>/g={z/.4:.7f} D={th[2]:.7f}'; print(s); o.write(s+'\n')
for g,f in ((.3,1.8),(.4,2.4)):
    pass
