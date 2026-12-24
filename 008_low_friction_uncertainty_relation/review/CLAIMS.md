# Claims for the referee of note 008 (no reasoning given on purpose)

System. One particle, mass 1, temperature 1, on a circle of length L = 2 pi with a smooth periodic potential V(x), friction g, constant force f:
dx = v dt, dv = (-V'(x) + f - g v) dt + sqrt(2 g) dW. Y = displacement over time t. At long times <Y> = <v> t, Var Y = 2 D_f t, and at f = 0 the fourth
cumulant of Y is 24 lam4 t. Uncertainty product Q = 2 f D_f / <v>. Notation for E > U := max V:
J(E) = int_0^L sqrt(2(E - V)) dx, T(E) = dJ/dE. Z = sqrt(2 pi) int_0^L e^{-V} dx.

- K1. For every smooth periodic V, the product J(E) T(E) is a nonincreasing function of E on E > U, and J T >= L^2.
- K2. (Known, Risken.) As g -> 0 at f = 0:  g D_0 -> Lam2 = (2 L^2 / Z) int_U^inf e^{-E} / J(E) dE.  For V = cos x: Lam2 = 0.128850.
- K3. As g -> 0 at f = 0:  g^3 lam4 -> Lam4, with
    Lam4 = (2/Z) int_0^inf ( 4 p G + G^2/c ) dp + (Lam2^2/Z) * sum over trapped orbits families of int M_b(E)^2 e^{E} / J_b(E) dE,
  where on the running states p(E) = L int_U^E dE'/J, c = L e^{-E}, m dp = T e^{-E} dE, G(p) = int_p^inf (c - Lam2 m) dq, and for a trapped orbit of energy
  E < U, J_b(E) is its action (full loop, 2 int sqrt(2(E-V)) dx) and M_b(E) the equilibrium weight int int e^{-H} dx dv of the phase-space region it encloses.
  For V = cos x: Lam4 = 0.14007 (of which 0.10466 from the first term and 0.03541 from the trapped states).
  For V = 0.5 cos x + 0.5 cos 3x + 0.2 sin 3x: Lam2 = 0.133782, Lam4 = 0.13461.
- K4. Lam4 >= 0 for every smooth periodic V in one dimension, with equality only for constant V. (So at low enough friction the equilibrium fourth cumulant
  of the displacement is positive.)
- K5. As g -> 0 with F = f/g fixed, Q/2 tends to a limit q(F) that depends on V and F only, and q(F) >= 1 for every V and every F: the long-time
  thermodynamic uncertainty relation holds in the one-dimensional low-friction limit at any drive. For V = cos x: q(0.5) = 1.2822, q(1) = 2.2609, q(2) = 8.358,
  and <v>/F -> 0.134216, 0.152009, 0.254735.
- K6. q(F) = 1 + F^2 Lam4/Lam2 + O(F^4) at small F.
- K7. For every V, q(F) is an increasing function of F and grows without bound as F -> infinity: at low friction, stronger driving always makes the
  current relatively noisier per unit of dissipation.
- K8. The same limits hold for a current with a position weight, int w(x) v dt, with q unchanged, whenever the mean of w over the circle is not zero.
- K9. Full-dynamics numbers (spectral solver, Fourier x Hermite, at finite g), V = cos x, f = 0:
  g = 0.1: g D = 0.2214118, g^3 lam4 = 0.2655515;  g = 0.0125: g D = 0.1584002, g^3 lam4 = 0.1787070.
  Driven, F = 1: g = 0.1: Q/2 = 2.343752; g = 0.0125: Q/2 = 2.301008.
  The approach to the limits in K2, K3, K5 is of order sqrt(g).
