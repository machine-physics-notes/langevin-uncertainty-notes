# Ritz: u = (1-Y^2) q(Y), weight p = e^Y/sqrt(1-Y^2); Gauss-Chebyshev quadrature
import numpy as np, scipy.linalg as la
from numpy.polynomial import chebyshev as C
n = 400; Y = np.cos((np.arange(n) + .5)*np.pi/n); w = np.pi/n*np.exp(Y)
for m in (4, 10, 20, 40):
    U = np.array([(1 - Y**2)*C.chebval(Y, np.eye(m)[j]) for j in range(m)]); dU = np.array([-2*Y*C.chebval(Y, np.eye(m)[j]) + (1 - Y**2)*C.chebval(Y, C.chebder(np.eye(m)[j])) for j in range(m)])
    print(m, la.eigh((dU*w)@dU.T, (U*w)@U.T, eigvals_only=True)[0])
f = (1 - Y**2)**1.5*np.exp(-.6*Y)
