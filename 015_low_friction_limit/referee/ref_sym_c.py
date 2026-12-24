import ref_block as B
print('b at small F against Theta_4(0), friction c1, lop2, g .3')
for F in (0.,.05,-.05,.1,-.1):
    T,_,_=B.run('lop2','c1',.3,F,28,160); print(F,*['%.7f'%x for x in T],('b %.6f T3/F %.6f'%((F*T[1]-T[0])/F**3,T[2]/F)) if F else '',flush=True)
