# Note 008: in one dimension the low-friction limit obeys the uncertainty relation, for every drive

AI-generated (Claude Fable 5.2), 2026-12-23. Not peer reviewed. Status and rating: see `NOTE.md`. Version 2: repairs asked for by the referee are in.

## Setting
One particle, m = T = 1, position x on a circle of length L = 2 pi, smooth periodic potential V, friction g, constant force f:
dx = v dt, dv = (-V'(x) + f - g v) dt + sqrt(2 g) dW.  Y = displacement in time t.  Long times: <Y> = <v> t, Var Y = 2 D_f t, fourth cumulant kappa4 t.
Uncertainty product Q = (entropy produced) Var Y / <Y>^2 = 2 f D_f / <v>.  The uncertainty relation is Q >= 2.
At weak force Q/2 = 1 + f^2 lam4/D + O(f^3) with lam4 = kappa4/24 taken at f = 0 (published: Saryal et al., arXiv:1907.10767, eqs. 5-6), so "Q >= 2 at weak force" is "kappa4 >= 0".

## The low-friction limit (classical reduction; this part is assumed, not proved here)
Let g -> 0 with F = f/g fixed. In time units 1/g the fast Hamiltonian motion averages out and only the energy E and the direction of travel remain
(Risken, The Fokker-Planck Equation, ch. 11, cited from memory, the book was not opened; Freidlin-Wentzell averaging on a graph; under drive, for the
cosine potential: Cheng and Yip, Physica D 297, 1 (2015), sec. 5, whose stationary densities and mean velocity are the ones below). The derivation is short:
with H = v^2/2 + V, dH = g (1 - v^2 + F v) dt + sqrt(2 g) v dW; average over one orbit at fixed E. For E > U := max V the particle runs, direction sigma = +1 or -1, with
  J(E) = int_0^L sqrt(2(E - V)) dx,   T(E) = J'(E) = int_0^L dx / sqrt(2(E - V)),   mean of v^2 over a period J/T,   mean velocity sigma L/T(E).
Below U it is trapped and its mean velocity is 0. On a running branch the averaged generator is
  A_F h = (1/T) e^{E} d/dE ( J e^{-E} dh/dE ) + F sigma (L/T) dh/dE.
Use the coordinate p = sigma L int_U^E dE'/J(E') on the running states (p = v for a free particle). Then with
  c(p) = L e^{-E},   m(p) = T J e^{-E}/L,   r(p) = c/m = L^2/(T J),
  A_F = (1 / (m e^{F p})) d/dp ( c e^{F p} d/dp ),   mean velocity of the state f(p) = -c'(p)/m(p).
The trapped states hang off the point p = 0 (h continuous there, fluxes add up; with several wells per period they form a tree); the force does nothing to
them on average. The weight m e^{Fp} on the line and the unchanged equilibrium weight on the trapped states has zero flux everywhere, including at the
junction (e^{Fp} = 1 there). So the reduced process is a REVERSIBLE diffusion on a line with a side branch, Z_F = int m e^{Fp} dp + M_trap. Predictions:
  <v> -> Lam1(F) = int (-c') e^{Fp} dp / Z_F = F int c e^{Fp} dp / Z_F,        g D_f -> Delta(F) = half the variance rate of the time integral of f,
  Q/2 -> q(F) := F Delta(F) / Lam1(F).

## Lemma
r(E) = L^2/(T J) is nondecreasing in E, with 0 < r <= 1 and r -> 1 as E -> infinity (and r -> 0 at the separatrix when V is not constant).
Proof. With s(x) = sqrt(2(E - V(x))) and mu_n = int s^n dx we have J = mu_1, T = mu_{-1}, T' = -mu_{-3}. So (J T)' = mu_{-1}^2 - mu_1 mu_{-3} <= 0 by Cauchy-Schwarz
(s^{-1} = s^{1/2} s^{-3/2}). And J T >= L^2, again by Cauchy-Schwarz. Equality only when V is constant.
One dimension enters twice: here, and in the reduction itself (energy and direction are the only slow variables).

Convention: r := 0 on the trapped states. Then -A_F p = f - F r on the whole graph, so Lam1(F) = F <r>_F.

## Theorem 1 (zero force: the fourth cumulant of the reduced process is never negative)
Let theta(k) be the largest eigenvalue of A_0 + k f, theta = Lam2 k^2 + Lam4 k^4 + ... (if the reduction holds, g D -> Lam2 and g^3 lam4 -> Lam4).
Then Lam2 = (2 L^2/Z) int_U^inf e^{-E}/J dE (the classical low-friction diffusion coefficient) and
  Lam4 = (2/Z) int_0^inf ( 4 p G + G^2/c ) dp + (Lam2^2/Z) sum over families of trapped orbits int M_b(E)^2 e^{E}/J_b(E) dE  >= 0,
  G(p) = int_p^inf (c - Lam2 m) dq >= 0,     M_b(E) = equilibrium weight of everything enclosed by the trapped orbit, J_b its action, Z = sqrt(2 pi) int e^{-V} dx,
with Lam4 = 0 only for a constant potential.
Proof. Fourth-order perturbation theory for the symmetric operator A_0 + k f (f is unbounded, f^2 <= C(1 + p^2); that the expansion is legitimate is routine
but is not written out here). Lam2 = <f, phi1>, phi1 = p on the line and 0 on the trap. Lam4 = E(chi) - Lam2 <p,p>, where -A_0 chi = f p - Lam2 and E is
the Dirichlet form. On the line the flux Phi = c chi' obeys Phi' = c' p + Lam2 m, so for p > 0, Phi = c p + G(p), with G(0) = Lam2 M_trap/2 >= 0 (half of what the
trap absorbs) and G(inf) = 0. Then int Phi^2/c = int c p^2 + 2 int p G + int G^2/c and 2 int p G = int p^2 (c - Lam2 m), which gives the formula after
subtracting Lam2 int m p^2. Sign of G. Write c - Lam2 m = c (1 - Lam2/r); r is nondecreasing (Lemma) and Lam2 = <r> < 1, so the integrand is negative for
p < p* and positive beyond; G(p) = int_p^inf of it is >= 0 for p >= p*, and for p < p* it equals G(0) minus the integral of a negative function, so G >= G(0) >= 0.
Equality. Lam4 = 0 forces G = 0, so c = Lam2 m, r is constant, the potential is constant.   QED
Free particle: c = m, Lam2 = 1, G = 0, Lam4 = 0 (the displacement is exactly Gaussian).

## Theorem 2 (any force: the reduced process obeys the long-time uncertainty relation)
If the reduction holds, Q/2 -> q(F) as g -> 0 at fixed F = f/g. For every F > 0 and every potential,
  q(F) = 1 + [ 2 F Cov_F(p, r) + E_F(psi) ] / <r>_F  >= 1,        where -A_F psi = F (r - <r>_F),
with q = 1 only for a constant potential. Cov_F and <.>_F are taken in the stationary state and E_F is the Dirichlet form, so E_F(psi) >= 0.
Proof (the identity is the second referee's, re-derived here). The process is reversible, so Delta = E_F(chi) with -A_F chi = f - Lam1. Since -A_F p = f - F r,
chi = p + psi. Then Delta = E_F(p) + 2 E_F(p, psi) + E_F(psi) = <r>_F + 2 F Cov_F(p, r) + E_F(psi), using E_F(p) = int c e^{Fp} dp/Z_F = <r>_F and
E_F(p, psi) = <p, -A_F psi>. Divide by Lam1/F = <r>_F. Sign of the covariance. Cov_F(p, r) = d<r>_F/dF. The law of |p| has density proportional to
m(|p|) cosh(F|p|) plus a fixed atom at 0 (the trap), which moves to the right in the monotone-likelihood-ratio order as F grows, and r is a nondecreasing
function of |p| (Lemma; r = 0 at the atom). So <r>_F is nondecreasing in F.
Equality. For a nonconstant potential the atom has positive weight and r is not constant, so the covariance is strictly positive; for a constant one r = 1, psi = 0.   QED
Second proof (the one found first; variational). Delta = sup_h [2 <f - Lam1, h>_F - E_F(h)]; the trial function h = alpha p gives
Delta >= F <f - Lam1, p>_F^2/Lam1, and F <f - Lam1, p>_F >= Lam1 reduces to Cov(p, 1/r(|p|)) <= 0 under the density proportional to c e^{Fp}, again by a
monotone likelihood ratio (p tanh(Fp) increases). This gives the weaker but explicit bound q >= (F <f - Lam1, p>_F/Lam1)^2 >= 1.
Small force. Cov_F(p, r) = F Cov_0(p^2, r) + O(F^3) with Cov_0(p^2, r) = (4/Z) int_0^inf p G dp, and psi' = F G/c + O(F^2) for p > 0, so
q = 1 + F^2 Lam4/Lam2 + O(F^4). Theorem 1 is the small-force end of Theorem 2 (referee's derivation; checked numerically in NOTE.md).
Corollary (differential mobility; added 2026-12-23). d Lam1/dF = <r>_F + F Cov_F(p, r) >= <r>_F > 0: the mean velocity of the reduced process increases
with the force, for every potential. (Whether the differential mobility of a 1D underdamped particle is always non-negative is open: Seifert,
arXiv:2609.21833v2, who proves it for weakly convex potentials.)
Large force. q is NOT monotone. It rises to a peak (giant diffusion between locked and running states) and returns to 1 as F -> infinity.

## What is and is not proved
- Proved: the Lemma, and Theorems 1 and 2 as statements about the reduced process (second referee: no blocking gap; `review/review.md`).
- Assumed: that the reduced process gives the g -> 0 limits of g D_f, <v> and g^3 lam4 (the classical low-friction reduction). For the diffusion coefficient at
  zero force this is a theorem (Hairer and Pavliotis, arXiv:0707.2352, Proposition 3.3 with formula (2.8), read in full by a reader agent, `review/citations.md`; their circle has length 1,
  and with L = 1 their formula is our Lam2). Under drive, the process-level limit, its stationary state and the mean velocity are published for the cosine potential (Cheng and Yip 2015, sec. 5,
  Theorem 5.1; their formula reproduces our Lam1(F) to six digits). For the driven variance and the fourth cumulant it is checked numerically only.
  A proof would need: averaging with gluing under drive, a spectral gap of order g, and convergence of the tilted eigenvalue near k = 0 (referee).
  The approach to the limit is slow, of order sqrt(g) numerically (logarithmic factors cannot be excluded).
- Scope: one dimension; force and friction both small with f/g fixed; long times. Nothing here covers intermediate friction, finite times, or g -> 0 at fixed f.
- Position weights: int w(x) v dt = (mean of w) times the displacement plus a bounded function of x, exactly, at every g. So for a weight of nonzero mean every
  long-time cumulant is rescaled by a power of that mean and Q, defined as (entropy produced)(variance)/(mean)^2, is unchanged.
- Two dimensions: the Lemma has no analogue, and a two-dimensional system with kappa4 < 0 exists (author's earlier note, not published; compare Pietzonka, arXiv:2110.02213).

## Numerical checks (all code in this folder; no number here comes from the proofs)
See NOTE.md for the tables.
