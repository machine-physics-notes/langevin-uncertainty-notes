import re,glob,numpy as np
ref=np.array([.1520091,.3436708,.6324360,1.2346052]); d={}
for f in glob.glob('../conv_g*.txt'):
    s=open(f).read(); g=float(re.search(r'g=([\d.]+)',s)[1]); d[g]=[float(x) for x in s.split('=')[-1].split()[:4]] if 0 else [float(x) for x in re.search(r'Theta1..4 =\s*([\d.\s]+)',s)[1].split()[:4]]
gs=sorted(d)
def fit(sel,k):
    r=np.sqrt(sel); A=np.vander(r,k+1,increasing=True); return np.linalg.lstsq(A,np.array([d[g] for g in sel]),rcond=None)[0][0]
print('resolved data, first-test window g=.00625,.0125,.025,.05,.1')
w=[g for g in gs if any(abs(g-x)<1e-6 for x in (.00625,.0125,.025,.05,.1))]
for k in (1,2,3,4): print(k,(100*(fit(w,k)/ref-1)).round(2))
print('4 smallest',gs[:4]); 
for k in (2,3): print('6 smallest, degree',k,(100*(fit(gs[:6],k)/ref-1)).round(3))
