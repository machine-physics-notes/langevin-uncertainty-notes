# Claims to referee (some may be wrong; say which)
dx = v dt, dv = (-V'(x) + gF - g v) dt + sqrt(2g) dW, x on a circle of length L = 2 pi, V smooth, nonconstant, finitely many critical points, Y = displacement.
theta_{g,F}(k) = lim (1/t) ln E exp(kY); Theta_{g,F}(kappa) = theta(g kappa)/g = sum_n Theta_n kappa^n. Limit: g -> 0 at fixed F.
Reduced process: the diffusion of the energy on the graph (running right, running left, trapped), obtained by averaging over orbits (Freidlin-Wentzell).
 1. For every n and F, Theta_n of the full dynamics converges to the coefficient of the reduced process. (So <v>, gD, g^3 kappa4/24 converge.)
 2. Exactly, at every g: Theta(kappa) = Theta(-kappa - F); hence F Theta_2 - Theta_1 = b(F) F^3 with b analytic near 0 and b(0) = Theta_4 at F = 0.
 3. For small force Theta_3 = b(0) F + O(F^3).
 4. For every nonconstant V and F2 > 0 there is g0 > 0 with: for all g < g0 and 0 < F <= F2, F Theta_2/Theta_1 > 1 strictly (long-time uncertainty
    relation), Theta_4 > 0 at F = 0, and d<v>/dF > 0 on [-F2, F2].
 5. V = cos x, F = 1: the reduced process has Theta_3 = 0.632436, Theta_4 = 1.234605.
Facts that may be taken as given (proved in ../008_low_friction_uncertainty_relation/THEORY.md): for the REDUCED process, F Theta_2 > Theta_1 for F > 0, Theta_4 > 0 at F = 0,
and dTheta_1/dF > 0, all strict for nonconstant V.
