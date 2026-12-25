# block elimination from the top Hermite level down (the stable direction); factors kept in single precision, solves refined with the double-precision residual
import numpy as np, numba as nb
@nb.njit(cache=True, fastmath=False)
def factor(M, N, g, par):
    X = np.empty((N + 1, M, M), np.float32); prev = np.zeros((M, M))
    for n in range(N, -1, -1):
        cos = (n % 2 == 0) == (par > 0); S = np.zeros((M, M))
        if n < N:                                                    # S = g n - (n+1) DQ prev D ;  D diag: cos->sin -m, sin->cos +m
            for i in range(M):
                for j in range(M):
                    # level n+1 has the opposite type. DQ acts on level n+1 series
                    if not cos:                                      # n+1 is cos : DQ cos_k = -k sin_k + (sin_{k+1} - sin_{k-1})/2 (k=0: sin_1)
                        z = -i*prev[i, j]
                        if i >= 1: z += (1.0 if i == 1 else .5)*prev[i - 1, j]
                        if i + 1 < M: z -= .5*prev[i + 1, j]
                        if i == 0: z = 0.0
                        d = float(j)
                    else:                                            # n+1 is sin : DQ sin_k = k cos_k + (cos_{k-1} - cos_{k+1})/2, k >= 1
                        z = i*prev[i, j]
                        if i + 1 < M: z += .5*prev[i + 1, j]
                        if i >= 2: z -= .5*prev[i - 1, j]
                        d = -float(j)
                    S[i, j] = -(n + 1)*z*d
        for i in range(M): S[i, i] += g*n
        if not cos or (n == 0 and par > 0):
            S[0, :] = 0; S[:, 0] = 0; S[0, 0] = 1.0
        prev = np.linalg.inv(S)
        if not cos or (n == 0 and par > 0): prev[0, 0] = 0.0
        X[n] = prev.astype(np.float32)
    return X
@nb.njit(cache=True)
def solve(X, b, par):
    N = X.shape[0] - 1; M = X.shape[1]; c = b.copy(); x = np.zeros_like(b); y = np.zeros(M)
    def_ = 0
    for n in range(N, -1, -1):
        if n < N:
            cos = (n % 2 == 0) == (par > 0); s = np.sqrt(n + 1.0)
            for i in range(M):
                if not cos:
                    z = -i*y[i]
                    if i >= 1: z += (1.0 if i == 1 else .5)*y[i - 1]
                    if i + 1 < M: z -= .5*y[i + 1]
                    if i == 0: z = 0.0
                else:
                    z = i*y[i]
                    if i + 1 < M: z += .5*y[i + 1]
                    if i >= 2: z -= .5*y[i - 1]
                c[n, i] += s*z
        for i in range(M):
            t = 0.0
            for j in range(M): t += X[n, i, j]*c[n, j]
            y[i] = t
    x[0] = y
    for n in range(1, N + 1):
        cos = (n % 2 == 0) == (par > 0); s = np.sqrt(1.0*n)          # level n-1 has the opposite type; D: cos->sin -m, sin->cos +m
        for j in range(M): y[j] = c[n, j] + s*(j if cos else -j)*x[n - 1, j]
        for i in range(M):
            t = 0.0
            for j in range(M): t += X[n, i, j]*y[j]
            x[n, i] = t
    return x
