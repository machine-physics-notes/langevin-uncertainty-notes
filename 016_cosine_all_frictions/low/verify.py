"""RIGOROUS (Arb balls, python-flint) evaluation of the final inequality of REPORT.md from a rational certificate. Uses no other file of this folder.
usage verify.py cert.json    prints a ball for the lower bound of Lam4 = g^3 l4, valid for ALL 0 < g <= g1"""
import sys, json
from flint import arb, acb, fmpq, ctx
ctx.prec=128
C=json.load(open(sys.argv[1])); a_,b_=map(int,C['g1'].split('/')); g1=arb(fmpq(a_,b_)); M,K=C['M'],C['K']
R=lambda k:arb(fmpq(C[k],C['den4'])); s,beta,beta2,c,a,chat,Lbar=[R(k) for k in ('s','beta','beta2','c','a','chat','Lbar')]
NE=K//2; assert len(C['e'])==len(C['e1'])==NE*M and min(C[k] for k in ('s','beta','beta2','c','chat','Lbar'))>0 and C['g1'][0]!='-'
grid=lambda k:[[arb(fmpq(C[k][i*M+j],C['den'])) for j in range(M)] for i in range(NE)]      # coefficient of h_{2i}(v) sin((j+1)x)
pi=arb.pi(); one=arb(1)
def ser(k):                                            # I_k(1) by its series; tail after 60 terms < 2 * next term
    t=arb(1)/(arb(2)**k*arb(k).gamma()*(k if k else 1)) if k else arb(1); S=t
    for m in range(1,60): t=t/(4*m*(m+k)); S+=t
    return S+arb(0,2*t.__float__()*1.01+1e-300)
I0=ser(0); NR=2*(M+3)+2; Iv=[ser(k) for k in range(max(NR,42))]; r=[(-1)**k*Iv[k]/I0 for k in range(len(Iv))]   # r_k = <cos kx>
cc=lambda i,j:(r[abs(i-j)]+r[i+j])/2; ss=lambda i,j:(r[abs(i-j)]-r[i+j])/2
def A_over_g(e):                                        # (A e)/g1 : dict m -> coefficients of h_m(v) cos(jx), j = 0..M+1
    q={}
    def add(m,j,x):
        q.setdefault(m,[arb(0)]*(M+2)); q[m][j]=q[m][j]+x/g1
    for i in range(NE):
        n=2*i; up=arb(n+1).sqrt(); dn=arb(n).sqrt()
        for k in range(1,M+1):
            x=e[i][k-1]; add(n+1,k,x*k*up)
            if n: add(n-1,k,x*k*dn); add(n-1,k-1,x*dn/2); add(n-1,k+1,-x*dn/2)
    return q
def u2(q): return sum((sum((v[i]*v[j]*cc(i,j) for i in range(M+2) for j in range(M+2)),arb(0))/m for m,v in q.items()),arb(0))   # |S^{-1/2} q|^2
def D2(e): return sum((2*i*sum((e[i][k]*e[i][l]*ss(k+1,l+1) for k in range(M) for l in range(M)),arb(0)) for i in range(1,NE)),arb(0))
Eb=arb(1)/2-Iv[1]/I0; Z=(2*pi).sqrt()*2*pi*I0
# certificate 1: Lambda2(g) <= Lbar
q1=A_over_g(grid('e1')); q1[1][0]+=1; L=u2(q1)+D2(grid('e1')); assert L<Lbar, L
# certificate 2: source Q = a v (E-Ebar) - s v ; vE = v^3/2 + v cos x, v^3 = sqrt6 h3 + 3 h1
e=grid('e'); q=A_over_g(e); q[1][0]+=a*(arb(3)/2-Eb)-s; q[1][1]+=a; q[3][0]+=a*arb(6).sqrt()/2; U=u2(q); De=D2(e)
# one-dimensional integrals over x in [0,pi], v0 = 2 sin(x/2); two-sided Gaussian tails t0,t2,t4 of 1,v^2,v^4 beyond v0
def parts(x):
    v0=2*(x/2).sin(); ph=(-v0*v0/2).exp()/acb(2*pi).sqrt(); t0=(v0/acb(2).sqrt()).erfc(); t2=2*v0*ph+t0; t4=2*v0**3*ph+3*t2; return v0,t0,t2,t4,(-x.cos()).exp()/acb(pi*I0)
def f_B(x,_): v0,t0,t2,t4,w=parts(x); return w*t2
def f_P(x,_): v0,t0,t2,t4,w=parts(x); return w*(t4-2*v0**2*t2+v0**4*t0)/4
def integ(f,A=0,Bd=None):
    z=acb.integral(f,acb(A),acb(pi if Bd is None else Bd)); return z.real
B=integ(f_B); P=integ(f_P); b1=4*pi*(-one).exp()/Z                     # |D p0|^2, |p0|^2, <v,p0>, p0 = sign(v)(E-1)_+
fk=[None]+[2*(-1)**k*Iv[k]/I0/k**2 for k in range(1,41)]
def f_w(x,_):
    W=acb(chat); d=acb(0)
    for k in range(1,41): W+=fk[k]*(k*x).cos(); d-=k*fk[k]*(k*x).sin()
    return x.cos().exp()*(d-x.sin()*W)**2
w2=(I0*integ(f_w)/pi).sqrt()+arb(0,1e-40); w2=w2*w2                     # Fourier tail k>40: far below 1e-40 (I_41(1) < 1e-60)
p2=c*c*P; vp=c*b1; l=2*vp-c*c*B; kap=arb(fmpq(17,10)); k0=(1+1/beta)*p2; co=2*s-k0-Lbar*(1+beta); ce=2*s-k0-kap-beta2
assert co>0 and ce>0 and Lbar*I0*I0<1 and l>0
C0=2*a*(3-Eb)*vp-a*a+2*s*(l-vp)-l*k0
val=C0-U/co-De/ce-(g1*Lbar)**2*w2/beta2
if __name__=='__main__':
    for n,v in dict(I0=I0,Ebar=Eb,B=B,P2=P,b1=b1,omega2=w2,Lambda2_bound=L,Lbar=Lbar,u2=U,De2=De,p2=p2,vp=vp,l=l,co=co,ce=ce,C0=C0).items(): print('%-14s'%n,v.str(15))
    print('g1 =',C['g1'],' grid',M,K,' LOWER BOUND for g^3 l4 on 0<g<=g1:',val.str(15),' positive:',bool(val>0))
