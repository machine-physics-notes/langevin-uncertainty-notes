import sys, numpy as np
from k4 import K4
from second_order import Ring, c12
V = [(1., .4), (-1.2, .9)]
Vf = [(-a, b) for a, b in V]            # -V(-x): cos -> -cos, sin -> +sin
x = 2*np.pi*np.arange(4096)/4096
def pot(V): return sum(a*np.cos(m*x)+b*np.sin(m*x) for m,(a,b) in enumerate(V,1))
LJ = 1/(np.exp(pot(V)).mean()*np.exp(-pot(V)).mean())
print('Lifson-Jackson g*D (overdamped):', LJ)
for g in (1.5, 20., 100.):
    S = K4(20, 60); R = Ring(20, 60)
    for name, P in (('V', V), ('-V(-x)', Vf)):
        D, l4, bad = S.solve(P, g)
        c = c12(R, P, [], .01*g, g)
        print('g', g, name, 'k4.py g*D %.8f lam4/D %.6f | driven g*D %.8f c2 %.6f' % (g*D, l4/D, g*c[3], c[1]))
# pure cosine, g=1: both
for g in (1.,):
    D, l4, bad = K4(20,60).solve([(1.,0.)], g); c = c12(Ring(20,60), [(1.,0.)], [], .01*g, g)
    print('cos x, g=1: k4.py D %.8f | driven D %.8f | D at f=.001: %.8f' % (D, c[3], c12(Ring(20,60), [(1.,0.)], [], .001*g, g)[3]))
