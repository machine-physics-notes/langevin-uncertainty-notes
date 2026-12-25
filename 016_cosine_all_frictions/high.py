# 016 high-friction end: explicit proof that l4(g) > 0 for all g >= G (V = cos x). Derivation in HIGH.md. All norms by the trapezoid rule on analytic periodic functions.
import numpy as np
n = 256; x = 2*np.pi*np.arange(n)/n; w = np.exp(-np.cos(x)); w /= w.sum(); k = np.fft.fftfreq(n, 1/n)
d = lambda f: np.real(np.fft.ifft(1j*k*np.fft.fft(f)*(np.abs(k) < n/2 - 1))); mean = lambda f: float((w*f).sum()); nr = lambda f: np.sqrt(mean(f*f))
def prim(f): F = np.fft.fft(f); assert abs(F[0])/n < 1e-13; F[0] = 0; F[1:] /= 1j*k[1:]; F[n//2] = 0; r = np.real(np.fft.ifft(F)); return r - mean(r)
q = np.exp(np.cos(x)); q /= q.mean(); chi = prim(q - 1); D0 = mean(q)                      # 1 + chi' = q = c e^V ;  D = D0/g
# z = chi + eta' :  -(z' + sin x z) = q - <q>  =>  (z e^{-V})' = -(q - D0) e^{-V}
W = np.exp(-np.cos(x)); u = prim(-(q - D0)*W); 
c = -np.mean((u*np.exp(np.cos(x)) - chi))/np.mean(np.exp(np.cos(x))); z = (u + c)*np.exp(np.cos(x)); eta = prim(z - chi)
print('checks:', np.abs(d(z) + np.sin(x)*z + q - D0).max(), np.abs(d(q) + np.sin(x)*q).max(), mean(chi), mean(eta), np.mean(z - chi))
Cinf = mean(eta*q) - mean(z*chi) + D0*nr(chi)**2; print('limit of g*l4 =', Cinf, '  limit of g*D =', D0)
ka = np.e*(1 + 1e-12)
def gerr(g):
    c1s = 2*(1 + ka**2) + (g*ka)**2; s = np.sqrt((1 + c1s)/g); Gam = ((s + np.sqrt(s*s + 4*ka))/2)**2; hb = ka + np.sqrt(c1s)/g
    a1 = nr(d(q))/g**2; b1 = nr(d(q))/g*hb; w2 = nr(q + d(z))/g
    a2 = (w2 + b1)/g + np.sqrt(Gam/g)*3*a1; b2 = (w2 + b1)*hb + Gam*3*a1
    E1 = a1 + b1; p1 = np.hypot(nr(chi), nr(q)/g)
    err = a2*nr(chi) + b2*nr(q)/g + a2*np.sqrt(2)*nr(q)/g + nr(eta)*a1 + nr(z)*(b1 + np.sqrt(2)*a1)/g + a2*b1 + (b2 + a2)*3*a1 + a1*(p1 + E1)**2 + D0/g*(2*p1*E1 + E1**2)
    return g*err, g*D0/g*nr(q)**2/g**2
for g in (50, 100, 200, 300, 500, 1000, 1500): e, s = gerr(g); print(g, 'g*error <=', e, ' lower bound of g*l4:', Cinf - s - e)
