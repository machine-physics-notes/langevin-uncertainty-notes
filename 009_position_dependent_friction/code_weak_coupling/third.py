from series import full, triple
F=lambda A,b,M,H: full(1,A,b,M,H,2,1)[1]
for M,H in ((12,60),(16,100)):
    h=[.08,.04,.02]; e=[(F(x,x,M,H)-F(x,-x,M,H))/(2*x**3) for x in h]
    r=[(4*e[i+1]-e[i])/3 for i in (0,1)]
    print(M,H,"odd-in-b difference",e,"Richardson",r,(16*r[1]-r[0])/15)
for M,H in ((3,40),(6,120)):
    print("series",M,H,triple(1,M,H,2,1,4,[(2,1)])[(4,2,1)])
