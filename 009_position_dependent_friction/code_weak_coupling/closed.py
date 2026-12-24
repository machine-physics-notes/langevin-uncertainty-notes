"""Closed forms: a=J2/g^7, c=2 J1/g^5, d=J0/(2 g^3), J_n = int_0^inf y^n exp(-phi(y)/g^2) dy, phi=y-1+e^-y.
Quadrature (route 1) and the positive series J_n from generating sum (route 2, log-derivatives of sum)."""
import numpy as np
from scipy.integrate import quad


def Jq(g):
    e = 1 / g**2
    phi = lambda y: y + np.expm1(-y) if y > 1e-3 else y*y/2 - y**3/6 + y**4/24 - y**5/120
    s = min(1.0, 1.0) * (g if g < 1 else g*g)  # length scale
    pts = [0, 1, 2, 4, 6, 9, 13, 20, 40, 80, 200, 800]
    out = []
    for n in range(3):
        f = lambda u: u**n * np.exp(-e * phi(s*u))
        out.append(s**(n+1) * sum(quad(f, pts[i], pts[i+1], epsabs=0 if i < 4 else 1e-300, epsrel=1e-13, limit=200)[0]
                                  for i in range(len(pts)-1)))
    return out


def Jser(g):
    """I(p)=int e^{-p y + e(1-e^{-y})}dy = sum_j e^j/(p)_{j+1}, at p=e ; J1=-I', J2=I'' (all terms positive)."""
    e = 1 / g**2
    J0 = J1 = J2 = 0.0
    lt = 0.0; h1 = 0.0; h2 = 0.0
    for j in range(200000):
        lt += (np.log(e) if j else 0.0) - np.log(e + j)
        h1 += 1/(e+j); h2 += 1/(e+j)**2
        t = np.exp(lt)
        J0 += t; J1 += t*h1; J2 += t*(h1*h1 + h2)
        if t*(h1*h1+h2) < 1e-18*J2 and j > 5:
            break
    return [J0, J1, J2]


def acd(g, J=Jser):
    J0, J1, J2 = J(g)
    return J2/g**7, 2*J1/g**5, J0/(2*g**3)


def window(g):
    J0, J1, J2 = Jser(g)
    r = np.sqrt(J1*J1 - J0*J2/2)
    return g*g*(-J1-r)/J2, g*g*(-J1+r)/J2


if __name__ == "__main__":
    print("g  a  c  d  c^2-4ad  r1  r2  min(lam4/b^2)  maxreldiff(quad,series)")
    for g in (0.05, .1, .2, .5, 1, 2, 4, 8, 16):
        a, c, d = acd(g); q = acd(g, Jq)
        r = window(g)
        rd = max(abs(x/y-1) for x, y in zip((a, c, d), q))
        print(f"{g:<5} {a:.10g} {c:.10g} {d:.10g} {c*c-4*a*d:.6g} {r[0]:.9f} {r[1]:.9f} {d-c*c/4/a:.8g} {rd:.1e}")
    k = np.sqrt(2/np.pi); q = np.sqrt(1-np.pi/4)
    print("small g predicted r/g:", -k*(1+q), -k*(1-q))
    for g in (.2, .1, .05, .02, .01, .005):
        r = window(g); print(g, r, r[0]/g, r[1]/g)
    print("large g: g*a, g^4*(c^2-4ad)/a^2, (mid+1/2)*g^4, 2g^2*halfwidth")
    for g in (4, 8, 16, 32):
        a, c, d = acd(g); r = window(g)
        print(g, g*a, g**4*(c*c-4*a*d)/a**2, ((r[0]+r[1])/2+.5)*g**4, (r[1]-r[0])*g*g)
