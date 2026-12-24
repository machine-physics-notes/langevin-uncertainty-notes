# A proof of the low-friction limit of note 008, for the drift, the diffusion coefficient and all cumulants, also under drive

AI-generated (model: Claude Opus 5.6, by Anthropic), 2026-12-24. Not peer reviewed. Version 2: the repairs asked for by the referee (`referee/REPORT.md`, R1 to R7) are written in. Version 3, same day: two slips
of wording repaired (time unit in Step 0, meaning of the star for complex F in Step 4) and Step 6 added, after comments by OpenAI Codex (GPT-6), which had been asked to review Step 5. Version 4, same day, after a
review of the whole note by another session of Claude Opus 5.6: Step 7 added, the order of the limits stated wherever it matters, the condition for uncorrelated friction and the values at F = 8 in Step 6 corrected. Codex then checked
Steps 6 and 7 with programs and derivations of its own. It found the same signs, coefficients and corrected values, and a gap in the first form of Lemma 4; the present form, with stopping times, is its proposal, and it found no error in the way it is written here. Version 5, same day,
after a review of Step 7 by a further session of Claude Opus 5.6 (`referee/REPORT_2.md`): two missing remarks added in (a) and (d), the next order given, and Theorem F added. That session found the friction profile of Theorem F by adding up the orders; the proof is written here.
Version 6, same day, after a review of Theorem F by one more session of Claude Opus 5.6 (`referee/REPORT_3.md`), which derived it by another route: Theorem F now carries a term of order F^-2 in the friction (found by that session, derived again
here), its proof states the remark on averages that was missing, and two sentences on how strong the drive must be at low friction are corrected in Steps 6 and 7; they were false in general. Codex has not checked Theorem F.
Notation of `THEORY.md` of note 008 (m = T = 1).

## Credits (see `prior_art.md` for reading depth)
- Low-friction limit of g D at zero force: M. Hairer, G. Pavliotis, arXiv:0707.2352, Theorem 1.1, Proposition 3.3. For small F the drift and g D are close to a
  corollary of friction-uniform decay estimates of A. Iacobucci, S. Olla, G. Stoltz, arXiv:1702.03685, Theorems 2 and 3, combined with that paper.
- An energy bound in place of a spectral gap, at zero force for V = B cos x: D. Titov, physics-commons issue #2507 (2026-12-17; posted, not peer reviewed).
- Mean velocity of the limiting graph process under drive: L. Cheng, N. K. Yip, Physica D 297 (2015), section 5; they do not treat the diffusion coefficient.
- The symmetry in Step 4 for this model: L. P. Fischer, P. Pietzonka, U. Seifert, arXiv:1712.01216, eq. (33). The expansion (S): S. Saryal et al., arXiv:1907.10767, eqs. (5)-(6);
  for the tilted ring also physics-commons issues #5105 (Titov) and #4977 (Qian, Yu). Not new here.
- Differential mobility: U. Seifert, arXiv:2609.21833, proves it positive at any friction when V'' < 1/4 in units with time m/g, a condition that fails as g -> 0 at fixed V.
- Function space, density and compactness: D. Albritton, S. Armstrong, J.-C. Mourrat, M. Novack, arXiv:1902.04037, Propositions 2.2, 3.8 and 6.9.
- Not found in 45 requests: Theorem A for arbitrary F and for cumulants beyond the drift, Theorem B. That search did not ask about friction that varies with position. For the
  reduced-process form of Theorem C two earlier searches (note 009, 40 and 30 requests) found nothing; for the full-dynamics Theorem C
  only a short search was made (5 queries on arXiv and OpenAlex, titles only; nothing on friction that varies with position). For Theorem D no search was made, for Theorem E another short one (10 queries on the same two
  sites, titles only; nothing found).
- Theorem E with constant friction is a result of F.-Y. Kuang, physics-commons issue #6090 (2026-12-23; posted, not peer reviewed). So is much of the method: for constant friction the uniform bound of Lemma 4, with another
  proof, and an expansion of the same kind as (d) are in sections 2 to 4 of #6090. New here are the variable z = v - F + g C, friction that varies, and the proof with two copies. The change of variable in Step 7 and the case V = -A cos x, c = 1 + eps cos x of the rule were found
  earlier in this project (unpublished).
- The term g^2 <C^2>/F^2 of Theorem E has an overdamped counterpart in print: D. Dan, A. M. Jayannavar, Phys. Rev. E 66, 041106 (2002), arXiv:cond-mat/0207350, eq. (8): in a flat potential friction that
  varies like 1 - lambda sin x makes D larger at large force, by the factor 1 + lambda^2/2 = <c^2>.
  That is the regime F much smaller than g; Theorem E needs F much larger than g.
- Unread: B. Lindner, I. M. Sokolov, Phys. Rev. E 93, 042106 (2016); L. P. Fischer's thesis, doi 10.18419/opus-11277. With a friction that varies like cos x the model is also that of a Josephson junction with a cos(phi) term in
  its conductance, at high bias; the older work on noise there (A. B. Zorin 1981; K. K. Likharev's book) was not accessible and may contain a case of Theorem E.

## Setting
x on a circle of length L, V smooth on it with finitely many critical points, dx = v dt, dv = (-V' + gF - g v) dt + sqrt(2g) dW, Y = displacement.
H = v^2/2 + V, mu = e^{-H} dx dv / Z, (.,.) and |.| = inner product and norm of L^2(mu), 1 = the constant function.
A = v d_x - V' d_v (antisymmetric), D = d_v, D* = v - D, S = -D*D. The generator is L = A + g S + g F D. Put
  T = T_{g,F} = -L/g = -A/g + D*D - F D.
H1v: functions with |f|^2 + |Df|^2 finite; H-1v: its dual for the pairing (.,.); Hhyp: f in H1v with Af in H-1v.
W = { f in H1v : A f = 0 }: functions constant along the orbits of the Hamiltonian flow, that is functions of the energy on each branch (running right, running
left, each trapped family), continuous where branches meet.
Reduced problem: the form a_F(f, w) = (Df, Dw) - F (Df, w) on W. On a branch Df = v f'(E), so (Df,Dw) = sum over branches of int f' w' J e^{-E} dE/Z and
(Df, w) = sum over sigma of sigma L int f' w e^{-E} dE/Z on the running branches and 0 on trapped ones (v averages to 0). This is the form of -A_F of 008.

Continuity at the junctions. For almost every x the map v -> f(x,v) is in H1_loc, so continuous. At such an x with V(x) < U = max V it passes at energy U
from each running branch into the trapped family that contains x; the same argument works at lower junctions. Conversely a function that is H1 on each branch
with weight J e^{-E} and continuous at the junctions is in W.

## Tools
(G) |v f| <= |f| + 2 |Df|.  [int v^2 f^2 = int f^2 + 2 int v f Df in the Gaussian variable.] So multiplication by v, D and D* map H1v -> L2, H1v -> L2, L2 -> H-1v boundedly.
(P) For f, w in Hhyp: (Af, w) + (f, Aw) = 0, and so (Tf, f) = |Df|^2 - F (Df, f).  [Density of smooth functions in Hhyp: Albritton, Armstrong, Mourrat, Novack,
    arXiv:1902.04037, Proposition 2.2. Their space has v d_x in place of A and weight dx times Gaussian; V' D f is in L2 and e^{-V} is bounded above and below, so it is the same space.]
(K) A set bounded in H1v on which Af is bounded in H-1v is precompact in L2(mu).  [Same paper, Proposition 3.8, on the torus.]

## Step 0: fixed g
For lambda > F^2/2 + 1 the form (Tf,f) + lambda |f|^2 >= (1/2)|Df|^2 + |f|^2. Existence of a solution f in H1v of (T + lambda) f = rho, rho in H-1v, by Lions' projection
lemma with smooth compactly supported test functions; then Af is in H-1v, so f is in Hhyp and unique by (P). So R = (T + lambda)^{-1} is bounded H-1v -> Hhyp and compact on
L2 by (K). R is the resolvent of the process in the time unit 1/g of T: for bounded smooth rho the probabilistic resolvent int_0^inf e^{-lambda t} E rho(X_{t/g}) dt is bounded, smooth and solves the equation; testing with a
cut-off in v times the solution puts it in H1v, and uniqueness identifies it with R rho. The transition density is strictly positive (Hoermander's condition and
controllability), so R is positive and irreducible. R 1 = 1/lambda with 1 > 0, hence (Jentzsch, Krein-Rutman) 1/lambda is the spectral radius and an algebraically simple eigenvalue of R and of its adjoint. So
  ker T = constants; the adjoint equation T* h = A h/g + D*D h - F D* h = 0 has one solution h = h_{g,F} in Hhyp with (h,1) = 1, and h > 0: h mu is the stationary law;
  T f = rho in H-1v is solvable iff (rho, h) = 0, uniquely up to constants.

## Step 1: the stationary density converges
Lemma 1. Let g_n -> 0, F_n -> F. Then h_n = h_{g_n,F_n} converges in H1v to the unique h0 in W with h0 >= 0, (h0,1) = 1 and
  (Dh0, Dw) = F (h0, Dw) for all w in W;     explicitly h0 = e^{Fp}/Z_F, p the coordinate of 008 (p = 0 on trapped states).
Proof. (P) gives |Dh|^2 = F (h, Dh), so |Dh| <= |F| |h|. Bounded: suppose |h_n| -> infinity along a subsequence, w_n = h_n/|h_n|. Then |Dw_n| <= |F_n|, and
A w_n = -g_n (D*D - F_n D*) w_n -> 0 in H-1v. By (K) w_n -> w0 in L2, |w0| = 1, w0 >= 0; but (w0,1) = lim 1/|h_n| = 0, so w0 = 0, a contradiction.
Limit: so h_n is bounded in H1v and A h_n -> 0 in H-1v; by (K) a subsequence converges in L2 and weakly in H1v to h0, A h0 = 0, h0 in W, (h0,1) = 1. For w in W test the
equation: (A h_n, w) = -(h_n, A w) = 0, so (Dh_n, Dw) = F_n (h_n, Dw); pass to the limit.
Uniqueness: every point of the energy graph separates it into two parts. Take w = 1 beyond a short ramp and 0 before it (w is in W): the flux J e^{-E} h0' - F sigma L e^{-E} h0
(without the second term on trapped edges) vanishes on every edge. So h0 is constant on trapped edges and proportional to exp(F sigma L int dE/J) on running ones; continuity
fixes the rest.
Strong convergence: |Dh_n|^2 = F_n (h_n, Dh_n) -> F (h0, Dh0) = |Dh0|^2 (put w = h0). With weak convergence this gives convergence in H1v. All subsequences have the same limit. QED

## Step 2: the Poisson equation, uniformly
Lemma 2. Let B be a bounded interval. There are g0, C such that for g < g0, F in B and (rho, h_{g,F}) = 0 the solution of T f = rho, (f,1) = 0, obeys |f| + |Df| <= C |rho|_{H-1v}.
If g_n -> 0, F_n -> F and rho_n -> rho strongly in H-1v, then f_n -> f0 in H1v, where f0 in W, (f0,1) = 0 and a_F(f0, w) = (rho, w) for all w in W.
Proof. If the bound fails there are rho_n -> 0 in H-1v with solutions |w_n| + |Dw_n| = 1. By (P), |Dw_n|^2 = F_n (Dw_n, w_n) + (rho_n, w_n). A w_n = g_n (D*D w_n - F_n Dw_n - rho_n) -> 0 in H-1v.
So w_n -> w0 in L2 along a subsequence, w0 in W, (w0,1) = 0, and testing with w in W gives a_F(w0, w) = 0. Hence w0 is constant: on a trapped edge a ramp
gives zero flux J e^{-E} w0' = 0; on a running edge the equation says (J e^{-E} w0')' + F sigma L e^{-E} w0' = 0, so J e^{-E} w0' = C exp(-F sigma L int dE/J), and
int w0'^2 J e^{-E} dE finite forces C = 0 (the integrand would grow like e^{E} up to exp(O(sqrt E))). So w0 = 0. Then |Dw_n|^2 -> 0 by the identity, and |w_n| + |Dw_n| -> 0, a contradiction.
Convergence: f_n is bounded in H1v by the first part, so along a subsequence it converges in L2 and weakly in H1v; the limit solves the reduced equation, which has one
solution with mean zero by what was just shown. |Df_n|^2 = F_n (Df_n, f_n) + (rho_n, f_n) -> F (Df0, f0) + (rho, f0) = |Df0|^2, so the convergence is strong in H1v. QED

## Step 3: cumulants
Lemma 3 (fixed g). Let the initial law have a density in L2(mu) with respect to mu (the stationary law does). There are k0, delta > 0 with
  E e^{kY_t} = c(k) e^{t theta(k)} (1 + O(e^{-delta t})) uniformly for complex |k| < k0, c and theta analytic, c(0) = 1, theta(k) the eigenvalue of L + k v that starts at 0.
Hence (Cauchy's formula) (n-th cumulant of Y_t)/t -> theta^(n)(0).
Proof. Let P_t = e^{tL} on L2(mu). (P) in its time-dependent form bounds u(t) = P_t f in L2((0,1); H1v) by C |f|, and then (d_t - A) u is bounded in L2((0,1); H-1v); as V' D u is in L2, so
is (d_t - v d_x) u, and (d_t + v d_x) w for w(t,x,v) = u(t,x,-v). By Albritton et al., Proposition 6.9 (compact embedding of the time-dependent space in L2, for x in a bounded
interval: take one period), applied to w, f -> u is compact from L2(mu) into
L2((0,1); L2(mu)). Since |P_1 f|^2 <= C int_0^1 |u(s)|^2 ds, P_1 is compact. It is positive with a strictly positive kernel and P_1 1 = 1, so 1 is its spectral radius, simple, and the only
eigenvalue on the unit circle: there is a gap. The tilted semigroup exp(t(L + kv)) is given by the Duhamel series: v maps L2((0,1);H1v) into L2((0,1);L2) by (G), and the energy
estimate with a source in L2((0,1);L2) closes, so the series converges in norm for small |k| (uniformly for t in [0,1]) and is analytic in k. Analytic perturbation of the simple isolated eigenvalue of P_1
gives the statement (the eigenfunction lies in H1v and is analytic in k, so its derivatives obey the recursion below); the semigroup represents E e^{kY_t} by the Feynman-Kac formula. QED
Put k = g kappa; g^{-1}(L + g kappa v) = -T + kappa v and let Theta_{g,F}(kappa) be its eigenvalue near 0, so theta(k) = g Theta(k/g): <v> = Theta_1, D = Theta_2/g,
lam4 = Theta_4/g^3 with Theta = sum Theta_n kappa^n.
Recursion: phi_0 = 1, (phi_n, h) = 0 for n >= 1,
  Theta_n = (v phi_{n-1}, h),    T phi_n = v phi_{n-1} - sum_{j=1..n} Theta_j phi_{n-j}.
Theorem A. As g -> 0, F_n -> F: every Theta_n converges to the corresponding coefficient of the reduced process (form a_F on W, observable v averaged over orbits).
Proof. By induction phi_{n-1} converges in H1v; by (G) v phi_{n-1} converges in L2; h converges in L2; so Theta_n and the right side converge, and Lemma 2 gives phi_n
(changing the normalisation from (.,1) to (.,h) is harmless). Testing with w in W only sees orbit averages of v. QED
In particular <v> -> Lam1(F), g D -> Delta(F), g^3 lam4 -> Lam4: the statements that note 008 assumed.

## Step 4: the sign for the full dynamics
Symmetry. Let R f(x,v) = f(x,-v). R A R = -A, R D R = -D, so R (L + k v)* R = A + g S + g F (D - v) - k v = L - (gF + k) v. Hence Theta(kappa) = Theta(-kappa - F).
Theta is analytic near kappa = 0 and depends on kappa through z = kappa (kappa + F):
  Theta = a z + b z^2 + ...,   so   <v> = a F,   g D = a + b F^2,   and   F g D - <v> = b(F) F^3,   b(0) = g^3 lam4 (F = 0).          (S)
(Theta is jointly analytic in (kappa, F) near (0, 0): simple isolated eigenvalue, and kappa v and F D are relatively bounded by (G). An analytic function invariant under
kappa -> -kappa - F is an analytic function of z and F.)
Uniformity. Take B = [-F2 - 1, F2 + 1]. The solvability condition moves with F, so use the bordered operator B_F f = T_F f + (f,1) 1. For rho in H-1v let c = (rho, h_F) and let f' solve
T_F f' = rho - c 1, (f',1) = 0; then B_F (f' + c) = rho. By Lemmas 1 and 2 B_F^{-1}: H-1v -> H1v is bounded uniformly in F in B and g < g0. Changing F by a complex delta changes B_F by
-delta D, bounded H1v -> L2, so a Neumann series inverts B_{F+delta} for |delta| < delta0 with delta0 independent of g. For complex F the star means the transpose for the bilinear pairing int f w dmu (no complex conjugation; for real F nothing changes). With h = (B_F*)^{-1} 1 and phi_n = B_F^{-1}(right side) up to constants,
h, phi_n and Theta_n are holomorphic on a complex neighbourhood N of B with bounds independent of g < g0. They converge on B, so by Vitali's theorem they converge locally uniformly on N,
with all F-derivatives (along every sequence g_n -> 0, and the limit is always the same).
b_g(F) = (F Theta_2 - Theta_1)/F^3 is holomorphic on N (the singularity at 0 is removable by (S)) and, by the maximum principle, converges uniformly near 0 too, to b_0(F).
By note 008, b_0(F) = Lam1 (q(F) - 1)/F^3 > 0 for F > 0 (Theorem 2, strict for nonconstant V) and b_0(0) = Lam4 > 0 (Theorem 1). b_0 is continuous, so it has a positive minimum on [0, F2].
Theorem B. Let V be nonconstant and F2 > 0. There is g0 = g0(V, F2) > 0 such that for the full dynamics, for all 0 < g < g0:
  (i) Q = 2 f D/<v> > 2 for every force 0 < f <= g F2;   (ii) the equilibrium fourth cumulant rate is > 0;   (iii) d<v>/df > 0 for |f| <= g F2.
Proof. (iii): d Theta_1/dF converges uniformly on [-F2,F2] to d Lam1/dF >= <r>_F, which has a positive minimum there (Corollary of 008). Since Theta_1 = 0 at F = 0, <v> > 0 for F > 0.
(i), (ii): b_g > 0 on [0,F2] and Q/2 - 1 = b_g(F) F^3/<v>; at F = 0 b_g is Theta_4. QED

## Step 5: friction that depends on position, and a proved violation
Let the friction be g c(x), c smooth and positive with mean 1 over the circle: dv = (-V' + gF - g c(x) v) dt + sqrt(2 g c(x)) dW. Then T = -A/g + D* c D - F D and (P) reads
(Tf,f) = (c Df, Df) - F (Df, f). Steps 0 to 3 go through with these changes: lambda > F^2/(2 min c) + 1 in Step 0, |Dh| <= |F| |h|/min c in Lemma 1, and strong convergence in the norm
(c Df, Df)^{1/2}, which is equivalent to |Df|; the reduced form has J_c(E) = int c(x) sqrt(2(E - V)) dx in place
of J in (c Df, Dw), and T(E) unchanged. The symmetry of Step 4 also holds (R commutes with D* c D), so Theorem A and (S) hold for every such c.
Theorem C. If Cov_x(c, V) = <cV> - <V> > 0 (averages over the circle), there is F1 such that for every F > F1 there is g0(F) > 0 with Q = 2fD/<v> < 2 for all 0 < g < g0(F):
the long-time uncertainty relation FAILS for the full dynamics, in one dimension, for the distance travelled.
Proof. By Theorem A Q/2 -> q(F), so it is enough that q(F) < 1 for large F. The reduced process is reversible and 008's identity holds with J_c:
  q = 1 + [2F Cov_F(p, r) + E_F(psi)]/<r>_F,   r = L^2/(T J_c),   -A_F psi = F (r - <r>_F),   p' = L/J_c.
As E -> infinity, J_c = sqrt(2E) L (1 - <cV>/(2E) + O(E^-2)), T = L (2E)^{-1/2} (1 + <V>/(2E) + O(E^-2)), so r = 1 + a/(2E) + O(E^-2), a = Cov_x(c,V), and p = sqrt(2E) + const + O(1/p).
The stationary weight on the right branch is, up to smooth factors 1 + O(1/p^2), a Gaussian in p centred at F + O(1) of width 1; the part p < F/2 of the graph has weight exp(-F^2/8 + O(F)). Hence
Cov_F(p, r) = -2a/F^3 + O(F^-4).
Bound on E_F(psi), by the explicit flux. Let n(dp) be the stationary probability, M(p) = n(everything on the far side of p from the peak), k(p) = L e^{-E} e^{Fp}/Z_F the weight of
the Dirichlet form on the line. Integrating the equation from an end, k psi' = -+ F int (r - <r>) dn over the part beyond p, so E_F(psi) = int (k psi')^2/k dp + trapped part.
 (1) p > F/2. The density of n and k are comparable there
     (r is bounded above and below) and Gaussian up to bounded factors, so the weighted Hardy (Muckenhoupt) inequality, applied on each side of the median, holds with a constant
     independent of F. The source
     F (r - <r>) is O(F^-2) in L2(n) on this part: r = 1 + a/(2E) + O(F^-4), and 1/(2E) varies by O(F^-3) over the width 1 of the peak. Contribution <= C F^-4 plus the
     exponentially small boundary term from (2).
 (2) 0 < p < F/2. |k psi'| <= F M(p)/min c (as r <= 1/min c), and M(p) <= C (1 + F) k(p) (the trapped weight is at most C k(0) and k increases on this range up to bounded factors), so the
     contribution is <= C F^2 (1+F)^2 int k dp = exp(-F^2/8 + O(F)).
 (3) p < 0 and trapped edges: |k psi'| <= F M/min c with M <= C k on the left branch, and M/J_c bounded on a trapped edge down to its bottom; same bound.
Together E_F(psi) = O(F^-4). So q = 1 - 4a/F^2 + O(F^-3) < 1 for large F. QED
(The expansion is the one of item 3 in the README of note 009. There it was a statement about the reduced process; the violations at finite friction in 009 are numerical.)

## Step 6: the sign at low friction and strong drive, for every friction profile
Proposed by OpenAI Codex (GPT-6) while it reviewed Step 5 (2026-12-24); derived again and checked by computer here (`sign_test.py`, `full_sign.py`).
Shift V so that <V> = 0; < > is the plain average over the circle. Put
  B(z) = <(1 - 2zV)^{-1/2}> <c (1 - 2zV)^{1/2}> = 1 + d z^j + O(z^{j+1}),   d not 0, j >= 1.
Such a j exists if V is not constant. For E > max V, B(1/(2E)) = T(E) J_c(E)/L^2 = 1/r(E), a real analytic function of E. If no such j existed, T J_c would be constant for all E > max V. But as E falls to
max V, T grows without bound (V >= max V - C x^2 near a maximum, so T contains int dx (2(E - max V + C x^2))^{-1/2}), while J_c tends to a positive number.
Theorem D. As F -> infinity, q(F) = 1 + 4 j d F^{-2j} + O(F^{-2j-1}). So for every F large enough there is g0(F) > 0 such that for all g < g0(F) the full dynamics has Q > 2 if d > 0 and Q < 2 if d < 0.
First cases. d = -<cV> if this is not 0 (Theorem C, and its mirror image). If <cV> = 0, the coefficient of z^2 is (3<V^2> - <cV^2>)/2; if this is not 0, j = 2 and
  q = 1 + 4 (3<V^2> - <cV^2>)/F^4 + O(F^-5).
If it is 0 too, the coefficient of z^3 is (5<V^3> - <cV^3>)/2, and so on. Constant friction gives 8<V^2>/F^4 > 0. In this order of limits friction that is uncorrelated with V can still break the relation, if the potential allows it: from
(max V - V)(V - min V) >= 0 every c with <c> = 1 and <cV> = 0 has <cV^2> <= -min V max V, and smooth positive c come as close to this as one likes. So a c with <cV> = 0 and d < 0 exists exactly when -min V max V > 3<V^2>. This is
so for V = cos(x)^7 and not for V = cos x (1 < 3/2). At a fixed average friction, and with a profile that may change with the drive, the restriction disappears: uncorrelated friction can then break the relation for every V that is not constant (Theorem F in Step 7).
Proof. On the right branch p = sqrt(2E) + b + O(E^{-1/2}) with a constant b; put y = p - b. Integrating p' = L/J_c term by term, E = y^2/2 + const + O(y^-2), and the expansions may be differentiated. So on p > F/2
  r = 1 - d y^{-2j} + O(y^{-2j-2}),   dr/dp = 2 j d y^{-2j-1} + O(y^{-2j-3}),   d^2r/dp^2 = O(y^{-2j-2}),
and with u = y - F both k and the density k/r of n with respect to p are, up to a common factor, exp(-u^2/2)(1 + O(F^-2)), uniformly. The rest of the graph has weight exp(-F^2/8 + O(F)), also when weighted with a
fixed power of p (Step 5). Taylor's formula for r at y = F and Var(u) = 1 + O(F^-2) give Cov_F(p, r) = 2 j d F^{-2j-1} + O(F^{-2j-2}).
E_F(psi): on p > F/2, |r - <r>_F| <= C F^{-2j-1} (1 + |u|). For u >= 0 integrate the flux from infinity: int_u^inf (1 + s) e^{-s^2/2} ds <= C e^{-u^2/2}, so |k psi'| <= C F^{-2j} k. For u < 0 integrate from
p = F/2; the same bound holds up to the flux that enters at F/2, whose contribution is exponentially small (Step 5, part 2). The other parts of the graph contribute exp(-F^2/8 + O(F)) as before. Together
E_F(psi) = O(F^{-4j}), and 4j >= 2j + 2. (No Hardy inequality is needed; for j = 1 this is the bound of Step 5.)
Put both into q = 1 + [2F Cov_F(p, r) + E_F(psi)]/<r>_F, with <r>_F = 1 + O(F^{-2j}). The strict sign passes to the full dynamics by Theorem A. QED
Example. V = cos(x)^7 on the circle of length 2 pi, c = 1 - t + t V^2/<V^2>, 0 <= t < 1: positive, mean 1, and uncorrelated with V for every t. <V^2> = 429/2048. The rule gives
(q - 1) F^4 -> +1.6758 for t = 0 (ordinary friction) and -0.1385 for t = 0.9. Quadrature of the reduced process on the whole energy graph: +2.187, +1.780, +1.701 and -0.177, -0.147, -0.141 at F = 8, 16, 32. At
t = 327184/393583 the terms up to F^-6 vanish, and the rule gives (q - 1) F^8 -> 3.773; quadrature: 12.21, 5.29, 4.53, 3.94 at F = 8, 12, 16, 32. (At F = 8 the trapped orbits still matter here: without them the value would be 9.07, the number given by
version 3.) Full dynamics at F = 8 and g = 0.1, 0.05, 0.025: Q/2 - 1 = 5.335e-4, 5.337e-4, 5.338e-4 for t = 0 (reduced process 5.340e-4), and +2.2e-5, -2.7e-5, -3.9e-5 for t = 0.9 (reduced process -4.33e-5). The
violation is tiny in this example. What it shows is that two friction profiles, both uncorrelated with the same potential, can give opposite signs. In Theorem D the order of the limits matters: by Step 7 the same system has Q > 2 at
strong drive for every fixed friction. If one simply adds the two formulas, they balance at the force gF = (8|d|/<C^2>)^{1/2} = 0.63 in the example (C as in Step 7). That is a rule of thumb and not a theorem, because neither proof
covers g -> 0 at a fixed product gF; the values just quoted for F = 8 change sign near gF = 0.65. For other profiles the next order of Theorem E, 8 g (<VC> + <C^2 V'>)/F^3 (Step 7, "Next order"), has the same size at fixed gF and has
to be added; here it is zero because V and c are even.

## Step 7: strong drive at a fixed friction
Theorem E. Let g > 0 be fixed, V and c smooth, c > 0, <c> = 1, <V> = 0, and let C be the function on the circle with C' = c - 1 and <C> = 0. As F -> infinity
  <v> = F + <cV>/F + O(F^-2),   g D = 1 + (g^2 <C^2> - 3 <cV>)/F^2 + O(F^-3),   Q/2 = 1 + (g^2 <C^2> - 4 <cV>)/F^2 + O(F^-3).
So from some force on the full dynamics has Q < 2 if g^2 <C^2> < 4 Cov(c,V), and Q > 2 if g^2 <C^2> > 4 Cov(c,V). If Cov(c,V) > 0, the relation fails at strong drive at every friction g below
g_c = 2 (Cov(c,V)/<C^2>)^{1/2}, an explicit number, and holds there at every g above it. If c is not constant and Cov(c,V) <= 0, it holds at strong drive at every friction.
Constant friction: both terms vanish, and Q/2 = 1 + 8 <V^2>/F^4 + O(F^-5) at every friction. That is a result of F.-Y. Kuang (physics-commons issue #6090, 2026-12-23), who proves more; the scheme below, carried two orders
further, gives the same two parts <v>/F = 1 - <V^2>/F^4 and g D = 1 + 7 <V^2>/F^4 (it is written out below, Theorem F with k = 0). Theorem E needs no condition on the critical points of V, and V may be constant.

Proof. < >_F is the stationary mean at force gF, < > the plain average over the circle, << >> the average over the circle and over a standard Gaussian in z. Constants do not depend on F. The letters U, W, R and D_F have their own
meaning in this step.
(a) Variables. Put z = v - F + g C(x). Since dC(x) = (c - 1) v dt,
  dx = (F + z - g C) dt,   dz = (U - g z) dt + sqrt(2 g c) dW,   U = -V' + g^2 C,   generator G = (F + z - g C) d_x + (U - g z) d_z + g c d_z^2.
The friction is now constant and only the strength of the noise varies. For the distance travelled Y this gives
  g Y_t + z_t - z_0 = g F t - int_0^t V'(x) ds + int_0^t sqrt(2 g c) dW.                                                                         (1)
Hence <v>_F = F - <V'>_F/g. Let phi be the function that Lemma 4 below gives for R = V' - <V'>_F (up to a constant factor, p = 1): it is smooth, grows at most like z^2, and G phi = V' - <V'>_F. (Two such solutions differ by a
constant, because the process forgets its start.) Ito's formula turns the integral of V' - <V'>_F into boundary terms minus int sqrt(2 g c) phi_z dW, so
  g D = <c (1 + phi_z)^2>_F.                                                                                                                       (2)
(b) Moments. G z^{2p} <= -p g z^{2p} + K_p for p = 1, 2, ..., so <z^{2p}>_F <= K_p/(p g).
(c) Lemma 4. Fix p and put W = 1 + z^{2p}. There are F0 and C_p such that for every F > F0 and every continuous R with |R| <= W and <R>_F = 0 there is a function psi with <psi>_F = 0 and |psi| <= C_p W for which
psi(X_t) - int_0^t R(X_s) ds is a martingale from every start X_0. (If R is smooth, psi is smooth and G psi = R.)
Proof. At one fixed F the process forgets its start exponentially fast in the norm with the weight W (condition (b), smooth positive transition density), so psi = -int_0^infinity P_t R dt exists, has stationary mean 0 and the martingale
property, and |psi| <= K_F W. The point is a bound that does not depend on F. Let two independent copies start at X^1 and X^2 and let U_2 = 1 + z_1^{2p} + z_2^{2p}. Choose r so large that, unless both |z_i| <= r, the sum of the two
generators applied to U_2 is at most -(p g/4) U_2 and applied to z_1^{4p} + z_2^{4p} is at most 0.
 Round, part 1: run both until |z_1| <= r and |z_2| <= r. The mean of the time integral of U_2 up to then is at most 4/(p g) times its value at the start.
 Round, part 2: let each copy run on until it reaches the point x = 0 of the circle or |z_i| = 3r/2, whichever comes first; the copy that stops first waits. While |z_i| < 3r/2 and F is large, v_i >= F/2, so this takes each copy a time of
 at most 2L/F (L = length of the circle), and in so short a time z_i moves by r/2 with a probability O(1/F) only. If a copy has reached 3r/2 the round has failed and ends here.
 Round, part 3: both copies are now at x = 0. From there use the distance travelled as the clock, for each copy its own. With distance = F s,
   dz_i = [F (U(F s) - g z_i)/v_i] ds + [2 g c(F s) F/v_i]^{1/2} dB_i,   v_i = F + z_i - g C(F s),   B_1, B_2 independent.
 While |z_i| <= 2r and F is large, F/v_i lies between 1/2 and 2, so the drift is bounded and the noise is bounded from above and from below, by numbers that do not depend on F. At equal s both copies are at the same place of the
 circle and differ in z only. Stop when z_1 = z_2, or when a copy reaches |z_i| = 2r, or at s = 1. With a probability of at least 2 delta > 0, independent of F and of the start, they stop because they meet. (Girsanov's theorem removes the
 bounded drift; the density of this change of measure has a second moment bounded independently of F, so an event of probability q without drift has probability at least a constant times q^2 with it. Without the drift, and with
 the noise continued beyond the box within the same bounds, z_1 and z_2 are two independent Brownian motions, each run at its own clock, and the clocks run between two fixed speeds. The event that the lower one goes to
 [1.6r, 1.8r] before the earliest possible clock value at s = 1 and stays there until the latest one, that the upper one does the same with [-1.8r, -1.6r], and that both stay in (-2r, 2r), has a positive probability, bounded
 from below for all starts in [-1.5r, 1.5r]; it turns their order round, so they must have met.)
 If they meet, both copies are in the same state, though in general at different times, and psi has the same value for both. In every case a round ends with both |z_i| <= 2r. Let D_F be the supremum of |psi(X^1) - psi(X^2)| over all pairs
 of states with |z_1|, |z_2| <= 2r. It is finite, because |psi| <= K_F W. The martingale property survives each stopping time: in part 1 because the mean of z_1^{4p} + z_2^{4p} stays bounded up to the stop, which makes psi along the
 stopped copies uniformly integrable; in parts 2 and 3 because times and states are bounded (in part 3 the generator and R are multiplied by the same F/v_i, which changes nothing). So psi(X^1) - psi(X^2) at the start of
 a round is the mean of this difference at the end of the round minus the mean of the difference between the two time integrals of R. For a start with both |z_i| <= 2r these integrals have means below a number K that
 does not depend on F, and at the end the difference is 0 with a probability of at least delta and at most D_F otherwise. Hence D_F <= K + (1 - delta) D_F, that is D_F <= K/delta. For arbitrary starts part 1 alone gives
 |psi(X^1) - psi(X^2)| <= C U_2 + K/delta; average over X^2 with the stationary law, for which <psi>_F = 0. QED
(d) Approximate solutions. Let R(x,z) be a polynomial in z with smooth coefficients, and G_0 = G - F d_x. For every N there are functions chi_0, ..., chi_{N+1} of the same kind and numbers r_0, ..., r_N, all independent of F, with
   d_x chi_{k+1} + G_0 chi_k = R 1_{k=0} - r_k   (k = 0, ..., N),
 and with chi_0 = alpha_0(z), a function of z alone, which removes the term F d_x chi_0. So chi = sum chi_k F^-k solves G chi = R - sum r_k F^-k + O(F^{-N-1}), the error being a polynomial in z with coefficients of that size. Each step asks that the right side of the equation for d_x chi_{k+1} has circle average 0. The part of
 chi_k that depends on z alone, alpha_k, is still free; it enters this average as g (alpha_k'' - z alpha_k'), and a polynomial in z can be matched by it (Hermite polynomials) once r_k takes care of the Gaussian mean. For k = 0 this reads g (alpha_0'' - z alpha_0') = (circle average of R) - r_0, so r_0 = <<R>>. Stationary
 means and (b) give <R>_F = sum r_k F^-k + O(F^{-N-1}); in particular
   <R>_F = <<R>> + O(1/F).                                                                                                                          (3)
 For R = V' the difference psi = phi - chi solves G psi = O(F^{-N-1}), and the right side has stationary mean 0. A constant added to phi changes nothing in (2); choose it such that <psi>_F = 0. By Lemma 4 |psi| <= C F^{-N-1} (1 + z^{2p}), and
 <G psi^2>_F = 0 (Ito's formula for psi^2, stopped at |z| = n, then n -> infinity) gives g <c psi_z^2>_F = -<psi G psi>_F = O(F^{-2N-2}). So
 phi may be replaced by chi in (2), with an error O(F^{-N-1}).
(e) Coefficients. For R = V': chi_0 = 0, chi_1 = V, r_0 = 0, and r_1 = -<<G_0 V>> = g <C V'> = -g <cV>. Then d_x chi_2 = g <cV> - (z - g C) V', so chi_2 = -z V + (function of x) + alpha_2(z), and the average at the next order asks for
 alpha_2' = -<cV>. Hence <V'>_F = -g <cV>/F + O(F^-2), which gives <v>, and phi_z = -(V + <cV>)/F^2 up to O(F^-3). By (2) and (3)
   g D = <c>_F - 2 <c (V + <cV>)>/F^2 + O(F^-3) = <c>_F - 4 <cV>/F^2 + O(F^-3).
 For <c>_F use that <G f>_F = 0. With f = C: F (<c>_F - 1) = -<(z - g C)(c - 1)>_F. With f = z C and f = C^2/2, and (3):
   F <z (c - 1)>_F = -<<z^2 (c - 1) - g z C (c - 1) + U C - g z C>> + O(1/F) = -<UC> + O(1/F) = -(<cV> + g^2 <C^2>) + O(1/F),   F <C (c - 1)>_F = -<<(z - g C) C (c - 1)>> + O(1/F) = O(1/F).
 So <c>_F = 1 + (<cV> + g^2 <C^2>)/F^2 + O(F^-3), and g D = 1 + (g^2 <C^2> - 3 <cV>)/F^2 + O(F^-3). Divide g F D by <v>_F. QED
Numbers (`strong_drive.py`, full dynamics): V = cos x, c = 1 + 0.9 cos x at F = 80: (Q/2 - 1) F^2 = -1.7965, -1.3944, +0.7354, +4.6795 at g = 0.1, 1, 2.5, 4, rule -1.7959, -1.3950, +0.7312, +4.6800; the sign changes at g_c = 2.108.
Next order. The same recursion in exact rational arithmetic (`expansion_exact.py`, random profiles) gives the terms of order F^-3 of <v>/F, g D and Q/2 as -g m, 7 g m + 2 g^3 <C^3> and 8 g m + 2 g^3 <C^3>, with m = <VC> + <C^2 V'>.
They vanish if V and c have a common mirror symmetry. Without it the corrections to the rule are of relative size 1/F: for V = 1.5 cos x, c = 1 + 0.7 sin x, g = 0.5 the number (Q/2 - 1) F^2 is -0.0228, +0.0143, +0.0364 at F = 20, 40, 80, and
the rule for F -> infinity is +0.0612. If <cV> = 0 and g is small, three terms have the same size at a fixed driving force f = gF, the one of Theorem D among them. Together they are
  [ <C^2> f^2 + 8 m f + 4 (3 <V^2> - <cV^2>) ] / F^4,
a rule of thumb and not a theorem, as in Step 6. If the bracket has a positive zero, then by this rule the drive F needed for the final sign grows like 1/g. In the example just given the zeros are f = 2.511 and 14.632, and the full dynamics
changes sign at f = 2.506 and 14.637 for g = 0.1. For the mirror image c = 1 - 0.7 sin x (m > 0) the bracket is positive for every f, and so was Q/2 - 1 at every force tried (`strong_drive.py`, part 4).

Theorem F. Zero correlation does not protect the relation, if the profile may change with the drive. Let V be smooth with <V> = 0, let g > 0 be fixed, and let the friction be g + h(x)/F + g eta(x)/F^2 with h and eta smooth, <h> = <eta> = 0
and <hV> = 0; let k' = h, <k> = 0. As F -> infinity
  <v>/F = 1 - (<V^2> + <kV> - <eta V>)/F^4 + O(F^-5),   g D = 1 + (<k^2> + 7 <kV> + 7 <V^2> - 3 <eta V>)/F^4 + O(F^-5),
  Q/2 = 1 + (<(k + 4V)^2> - 8 <V^2> - 4 <eta V>)/F^4 + O(F^-5).
First case, eta = 0 and k = -4V: the friction is g - 4 V'(x)/F = g (1 - 4 V'(x)/f) with f = gF the driving force, so it is raised by four times the ratio of the force of the potential, -V', to the driving force. Then Q/2 = 1 - 8 <V^2>/F^4 + O(F^-5).
So for every V that is not constant, at every friction g and every strong enough drive, there is a friction profile with the same average, not correlated with V, for which the relation fails; it differs from constant friction by a part of
relative size 1/F only. (k = -aV with |a - 4| < 8^{1/2} does it too. With constant friction the same term is +8 <V^2>/F^4.)
Second case, h = 0 and eta = bV: the friction is g (1 + b V/F^2), which is correlated with V, and Q/2 = 1 + (8 - 4b) <V^2>/F^4 + O(F^-5). So a variation as small as this breaks the relation at strong drive for every b > 2. A proof for constant friction
at strong drive therefore has to use that the friction is constant to relative precision 1/F^2.
Proof. Here c = 1 + h/(gF) + eta/F^2 and g C = k/F + g E/F^2 with E' = eta, <E> = 0. So G = F d_x + G_1 + G_2/F + G_3/F^2 with
  G_1 = z d_x - V' d_z + g (d_z^2 - z d_z),   G_2 = -k d_x + g k d_z + h d_z^2,   G_3 = -g E d_x + g^2 E d_z + g eta d_z^2.
For large F, c lies between 1/2 and 3/2, and U = -V' + g (gC) and v - F - z = -gC are bounded by numbers that do not depend on F. So (b), Lemma 4 and (d) hold with constants that do not depend on F; the recursion for chi_{j+1} has the additional
terms G_2 chi_{j-1} and G_3 chi_{j-2}.
 A remark used several times: a function R of x alone with <R> = 0 has <R>_F = O(F^-2). (Take f with f' = R in <G f>_F = 0: F <R>_F = -<zR>_F + O(1/F), and <zR>_F = O(1/F) by (3).) It applies to h, eta, M, kh, hV and kV', because
 <kh> = 0 and <kV'> = -<hV> = 0.
 Let M' = V, <M> = 0. For R = V' the recursion gives chi_0 = 0, chi_1 = V, chi_2 = -zV, chi_3 = z^2 V - g z M + (function of x), r_0 = r_1 = 0, r_2 = <kV'> = 0 and r_3 = g (<V^2> + <kV> - <eta V>), hence <v>. The part of chi_4 that depends
 on z alone has alpha_4' = 6 <V^2> + 3 <kV> - <eta V>: the circle average at the next order asks for
  g (alpha_4'' - z alpha_4') = const + <V' d_z chi_4> + <k d_x chi_3> - g <k d_z chi_3> - <h d_z^2 chi_3> + g <E d_x chi_2> = const - 6 g <V^2> z - g <kV> z - 2 g <kV> z + g <eta V> z.
 So phi_z = -V/F^2 + (2zV - gM)/F^3 + d_z chi_4/F^4 + O(F^-5) with << d_z chi_4 >> = 6 <V^2> + 3 <kV> - <eta V>. The stationary means follow from <G f>_F = 0 with f = zM, M, z^2 k, zk, k, zE, E:
  <zV>_F = -<V^2>/F + O(F^-2),   <V>_F = (<V^2> + <kV>)/F^2 + O(F^-3),   <z^2 h>_F = O(F^-2),   <zh>_F = -g (<k^2> + <kV>)/F^2 + O(F^-3),
  <h>_F = g (<k^2> + <kV> - <eta k>)/F^3 + O(F^-4),   <z eta>_F = -<eta V>/F + O(F^-2),   <eta>_F = (<eta V> + <eta k>)/F^2 + O(F^-3);
 for <zh>_F note also that <zk>_F = -<kV>/F + O(F^-2). Therefore, in units of F^-4:
  <c>_F - 1 = <k^2> + <kV> + <eta V>, because the two terms <eta k> cancel;
  2 <c phi_z>_F = 2 [ -(<V^2> + <kV>) - 2 <V^2> + 6 <V^2> + 3 <kV> - <eta V> + <kV> - <eta V> ] = 6 <V^2> + 6 <kV> - 4 <eta V>. Here the last <kV> is -<hM>, from the product of h/(gF) and -gM/F^3, and the last <eta V> comes from the product of
  eta/F^2 and -V/F^2. The product of h/(gF) and -V/F^2 gives only O(F^-5), because <hV>_F = O(F^-2) by the remark;
  <c phi_z^2>_F = <V^2>.
 The sum is g D - 1 by (2). Divide by <v>_F/F. QED
Numbers (`strong_drive.py`, part 3; `expansion_exact.py` confirms all coefficients exactly for random profiles): with the friction g - 4 V'/F and V = cos x, (Q/2 - 1) F^4 = -4.0272, -4.0251, -4.0024 at F = 60 and g = 0.5, 1, 3, rule -4. With the friction
g (1 + b V/F^2), V = cos x and F = 80: +2.0073 (g = 1, b = 1), -0.9942 (g = 1, b = 2.5), -3.9974 (g = 0.5, b = 4), rules +2, -1, -4.
The effect is not limited to very strong drive: V = 2 cos x, c = 1 + 0.9 sin x (<cV> = 0), g = 1.25, F = 4 has Q/2 = 0.9462, against 1.1083 with constant friction.

## What this does not say
g0 in Theorems B, C and D is not explicit (compactness argument). In C and D the limits are taken in the order: first g -> 0, then F large; in E the friction is fixed and only F grows, and how large F must be depends on g and is not
explicit either. In F the average friction is fixed and the friction profile changes with the drive; for a fixed profile without correlation E gives Q > 2 at strong enough drive. The rules of thumb for a fixed force gF are not proved. Nothing about moderate drive at friction of order one, about g -> 0 at a fixed force f, or about F2 -> infinity at low friction.
