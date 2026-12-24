import sys,json; sys.path.insert(0,r'.')
from solver1 import *
c,s=np.cos,np.sin; out=[]
V2=lambda x:c(x)+.4*s(x)-1.2*c(2*x)+.9*s(2*x)
x=grid(4001); LJ=lambda V:float(1/np.mean(np.exp(V(x)))/np.mean(np.exp(-V(x))))
for g in (.5,1.5,300.):
    D,l,t=solve(V2,g,101,120 if g<9 else 14); out.append(dict(V='cos x+.4 sin x-1.2cos2x+.9 sin2x',g=g,D=float(D),gD=float(g*D),lam4_over_D=float(l/D),tail=float(t)))
out.append(dict(Lifson_Jackson_this_V=LJ(V2),Lifson_Jackson_cos=LJ(c),reference_in_brief=0.21492))
D,l,t=solve(lambda x:.05*c(x),1,31,30); out.append(dict(weak_cos=float(l/D/.05**2),reference='4.835 (0.05), 4.845 closed form'))
# overdamped position-dependent friction check: gD -> 1/(<e^-V><gam e^V>)
gf=lambda x:1+.8*c(x-1); D,l,t=solve(c,300.,61,14,gf)
out.append(dict(posdep_overdamped_gD=float(300*D),lam4=float(l),exact=float(1/np.mean(np.exp(-c(x)))/np.mean(gf(x)*np.exp(c(x))))))
for o in out: print(o)
json.dump(out,open(r'validation2.json','w'),indent=1)
