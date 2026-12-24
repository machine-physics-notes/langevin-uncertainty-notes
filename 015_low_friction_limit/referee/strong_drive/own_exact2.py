"""next order F^-3 of gD for general c; exact fit, then exact test on new random cases"""
import io, contextlib, random
from fractions import Fraction as Q
from own_exact import Model, real, add, mul, one, dx, test

random.seed(11)
R = lambda: Q(random.randint(-9, 9), 10)


def case():
    V = real({1: (R(), R()), 2: (R(), R()), 3: (R(), R())})
    c = add(one, real({1: (R() / 4, R() / 4), 2: (R() / 4, R() / 4), 3: (R() / 8, R() / 8)}))
    g = Q(random.randint(1, 30), 10)
    with contextlib.redirect_stdout(io.StringIO()):
        v, gd, q = test(V, c, g, 3, '')
    m = Model(V, c, g)
    C, Cp = m.C, dx(m.C)
    W = m.mean(mul(V, C)) + m.mean(mul(mul(C, C), dx(V)))
    rest = gd[3] - 7 * g * W
    return g, rest, m.mean(mul(C, mul(Cp, Cp))), m.mean(mul(C, mul(C, C))), W, gd[3], v[3], q[3]


a = [case() for _ in range(2)]
# rest = b g <C C'^2> + k g^3 <C^3>
(g1, r1, x1, y1), (g2, r2, x2, y2) = a[0][:4], a[1][:4]
A = [[g1 * x1, g1 ** 3 * y1], [g2 * x2, g2 ** 3 * y2]]
det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
b = (r1 * A[1][1] - r2 * A[0][1]) / det
k = (A[0][0] * r2 - A[1][0] * r1) / det
print('b, k from two cases:', b, k)
for _ in range(4):
    g, r, x, y, W, d3, v3, q3 = case()
    print('new random case: predicted gD order 3 exactly:', d3 == 7 * g * W + b * g * x + k * g ** 3 * y, '  v order 3:', v3 == -g * W, '  Q/2 order 3:', q3 == 8 * g * W + b * g * x + k * g ** 3 * y, float(d3), float(r))
# order 5 for constant friction
V = real({1: (R(), R()), 2: (R(), R()), 3: (R(), R())})
with contextlib.redirect_stdout(io.StringIO()):
    v, gd, q = test(V, one, Q(13, 10), 6, '')
print('constant friction: coefficients of F^-5 in <v>/F, gD, Q/2:', v[5], gd[5], q[5], '; of F^-6:', float(v[6]), float(gd[6]), float(q[6]))
