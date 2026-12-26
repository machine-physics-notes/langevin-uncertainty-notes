MODEL: Anthropic Claude Opus 5.6 | extended thinking: on, effort level not visible to me | knowledge cutoff: October 2026 | tools: Bash/PowerShell, file read/write, plain python (numpy 2.4.3, scipy 1.17.1); one web fetch (arXiv abstract page) in Phase 2

# Referee review of note 008

# PHASE 1. Written Wed Dec 23 10:05:16 UTC 2026, before opening THEORY.md, NOTE.md or any .py / out_*.txt of the parent folder

Process note: the derivation and all numerics were finished before this text; the claims were therefore saved together here, not one by one.

## (a) My derivation
H = v^2/2 + V. Ito: dH = g(1 - v^2 + F v) dt + sqrt(2g) v dW. In slow time tau = g t, average over the fast orbit at fixed E
(HEURISTIC: the averaging principle and the gluing at the separatrix are taken from Freidlin-Wentzell theory, not proved here):
- running branch s = +-1: <v^2> = J/T, <v> = sL/T, so with J' = T
  A h = (1/T) e^E d/dE( J e^{-E} h_E ) + s F (L/T) h_E.
- trapped family: same with J_b, T_b and no F (the mean of v on a closed orbit is 0).
- gluing: h continuous, sum of outward fluxes J_b e^{-E} h_E (trapped) = sum over s of J e^{-E} h_E (running). For several wells the graph is a tree, same rule.
- Y = g^{-1} int u dtau + O(1), u = sL/T on running, 0 on trapped. Hence g D -> theta_2, g^3 lam4 -> theta_4, theta(k) = largest eigenvalue of A + k u.
With dp = s L dE/J: A h = (1/m)(c h')' + F (c/m) h' = (1/(m e^{Fp})) (c e^{Fp} h')', c = L e^{-E}, m = T J e^{-E}/L, and m u = -c'(p).
The stationary weight is e^{Fp} m on running states and e^{-H} on trapped ones (p = 0): all fluxes vanish, so detailed balance holds at the junction too.
Order 2 (F = 0): phi_1 = p, theta_2 = (2/Z) int_0^inf c dp = (2L^2/Z) int e^{-E}/J dE = K2.
Order 4: c phi_2' = c p + G for p > 0; trapped flux J_b e^{-E} phi_2' = Lam2 M_b(E); the two match at the junction since 2G(0) = Lam2 M_trap.
theta_4 = <phi_1 u phi_2> - theta_2 <phi_1^2> = Dirichlet(phi_2) - theta_2 <p^2>
        = (2/Z) int (c p^2 + 2pG + G^2/c - Lam2 m p^2) dp + (Lam2^2/Z) sum int M_b^2 e^E/J_b dE; int (c - Lam2 m) p^2 = int 2pG gives exactly K3.
Drive: A_F := <c/m>_F = <v>/F. Put phi = p + psi. For p > 0: c e^{Fp} psi' = F G_F, G_F(p) = int_p^inf e^{Fq}(c - A_F m) dq (mirror for p < 0), trapped flux F A_F M_b.
  q(F) = 1 + { 2F Cov_F(p, c/m) + F^2 A_F^2/Z_F sum int M_b^2 e^E/J_b dE + (F^2/Z_F) int G_F^2/(c e^{Fp}) dp (both signs of p) } / A_F.     (*)

## Claims
- **K1 TRUE (proved).** w = sqrt(2(E-V)): (JT)' = T^2 + J T' = (int 1/w)^2 - (int w)(int w^{-3}) <= 0 by Cauchy-Schwarz (1/w = w^{1/2} w^{-3/2}); JT = int w int 1/w >= L^2 likewise. Strict unless V constant.
- **K2 TRUE for the reduced process.** Chain (own finite-volume Markov chain from the SDE for E, out_chain.txt) 0.128850; quadrature 0.128850; full dynamics g D: free fit in sqrt g gives 0.1287 (out_fit.txt).
- **K3 TRUE for the reduced process.** Same formula derived. cos: 0.104662 + 0.035408 = 0.140070, chain 0.140072, eigenvalue of tilted chain 0.14005-0.14009; full dynamics extrapolates to 0.1398-0.1400.
  Two-harmonic: Lam2 0.133782, Lam4 0.134606 (quadrature), 0.134611 (chain). Wording: "sum over families", M_b counts everything enclosed, including enclosed separatrices.
- **K4 TRUE for the reduced process (proved).** c/m = L^2/(JT) is nondecreasing in p by K1, Lam2 = <c/m> with trapped states counted as 0. G' = -m(c/m - Lam2) changes sign once from + to -, G(0) = Lam2 M_trap/2 >= 0, G(inf) = 0, so G >= 0
  and Lam4 >= 0. Zero needs G = 0, i.e. JT constant, i.e. V constant. The sentence in brackets about small finite friction also needs the exchange of limits (heuristic, numerically supported).
- **K5 TRUE for the reduced process (proved).** In (*), Cov_F(p, c/m) = d<c/m>_F/dF, and c/m is a nondecreasing function of |p| whose law has weight (even weight) x cosh(F|p|), with monotone likelihood ratio in F > 0; so the covariance is >= 0 and q >= 1.
  Numbers: q = 1.282216, 2.260857, 8.358027 and <v>/F = 0.134216, 0.152009, 0.254735 reproduced; the chain, which does not use reversibility, agrees. 
- **K6 TRUE.** From (*): Cov_F = F Cov_0(p^2, c/m) = (4F/Z) int p G dp, so q - 1 = F^2 Lam4/Lam2. Numerically at F = 0.02: 1.087143 vs 1.087078 (cos), and four other potentials, out_formulas.txt.
- **K7 FALSE.** q rises, peaks and falls back to 1. cos: q(3) = 20.146, q(4) = 9.840, q(5) = 1.635, q(6) = 1.0188, q(10) = 1.00047. Same for all five potentials in out_formulas.txt, in the chain, and in the FULL dynamics
  (g = 0.0125: Q/2 = 15.85 at F = 3, 5.79 at 4, 1.294 at 5, 1.0106 at 6; out_full2.txt). V = const gives q = 1 at all F. Reason: at large F the locked states lose all weight and c/m -> 1.
  (My g = 0.0125, F = 8 full run is not resolved by the basis, tail 9e-4, and is discarded; g = 0.05, F = 8 gives 1.0019.)
- **K8 TRUE, with a wording caveat.** int w v dt = wbar Y + bounded periodic function of x: exact at every g, so every scaled cumulant is that of wbar Y. "The same limits" must read: D x wbar^2, lam4 x wbar^4, <v> x wbar.
  q is unchanged if it is defined as (entropy production)(variance)/(mean)^2; literally "2 f D/<J>" would pick up a factor wbar.
- **K9 TRUE.** My solver: g = 0.1: 0.2214118, 0.2655515, Q/2 2.343752. g = 0.0125 (M 72, N 1300): 0.1584002, 0.1787070, 2.3010077. Local exponents of the distance to the limit tend to 1/2 down to g = 0.003125 (0.52, 0.525, 0.46). I cannot exclude slowly varying log factors.
Wed Dec 23 10:05:16 UTC 2026

Late Phase 1 output (out_search.txt, 150 random potentials, 1-5 harmonics, summed amplitude 0.02 to 5; the run finished after THEORY.md was opened, script unchanged):
JT never increased, min(JT/L^2 - 1) = 3e-7, min Lam4 = 1.1e-4, min q = 1.0000002, and q(F) was non-monotone for 150 of 150 potentials.

# PHASE 2. THEORY.md line by line
| item | status |
|---|---|
| Q/2 = 1 + f^2 lam4/D + O(f^3) | by hand, from the fluctuation symmetry theta(k; f) = theta(-k-f; f): theta = a + b(f) y^2 + e(f) y^4 with y = k + f/2, so Q/2 = (b + 3ef^2/2)/(b + ef^2/2). Numerically (g = 0.5, asymmetric potential) 7.3590 at f = 0.01 against lam4/D = 7.3646, error linear in f |
| averaged generator, running and trapped | by hand (Ito), heuristic averaging; the full solver's limits agree with the chain built from it |
| p, c, m, r; A_F = (m e^{Fp})^{-1} d(c e^{Fp} d) | by hand, d/dE = (L/J) d/dp along each branch, F sigma (L/T) h_E = F (c/m) h_p |
| mean velocity = -c'/m | by hand for p > 0 and p < 0 |
| reversible with weight m e^{Fp}, trapped weight unchanged | by hand: e^{Fp} is continuous and equals 1 at p = 0, every flux of the weight vanishes, so also at the junction. Numerically: the stationary law of my chain (reversibility not used) tends to it, deviation 3e-6 to 2e-5 on the finest mesh, falling with the mesh |
| Lam1 = F int c e^{Fp}/Z_F | by hand (c continuous at 0, only c' jumps, so no boundary term), numerically 6 digits |
| Lemma, (JT)' <= 0, JT >= L^2 | by hand. r -> 0 at U holds because the second derivative of the potential is bounded, so 1/sqrt(U - V) is not integrable; it fails for a constant potential (r = 1), cosmetic |
| -A_0 p = f, also at the junction | by hand: outward fluxes +c(0) and -c(0) cancel |
| Lam4 = E(chi) - Lam2 <p,p> | by hand, theta_4 = <phi1 u phi2> - theta_2 <phi1^2>; numerically by chain and by eigenvalue |
| Phi = cp + G, G(0) = Lam2 M_trap/2, G(inf) = 0 | by hand |
| 2 int pG = int p^2 (c - Lam2 m), final formula, trapped term | by hand; numerically |
| G >= 0 | by hand; p* exists because Lam2 = <r> < sup r = 1 |
| equality only for constant potential (Thm 1) | true, not argued in the text: Lam4 = 0 forces G = 0, so c = Lam2 m, r constant, potential constant |
| Delta = sup[2<f~,h> - E_F(h)] | by hand (self-adjoint, <f~> = 0, so centring h is irrelevant); p is in the form domain, weights are Gaussian in p |
| E_F(alpha p) = alpha^2 Lam1/F; <f~,p>_F | by hand; boundary terms c p e^{Fp} vanish at 0 and infinity, the kink of c at 0 is harmless; numerically 6 digits (out_phase2.txt) |
| optimum in alpha, reduction to (*) | by hand; squaring is legitimate since F<f~,p> >= Lam1 > 0 |
| covariance / likelihood-ratio step | by hand: ratio p tanh(Fp) increasing, 1/r nonincreasing and integrable (log singularity). (*) and bound <= q confirmed for three potentials, F = 0.5 to 5 |
| equality only for constant potential (Thm 2) | true, not argued: a nonconstant potential gives M_trap > 0 and E_c[p/r] > 0, so (*) is strict; a constant one gives c = m, M_trap = 0, Q/2 = 1 |
| "Theorem 1's inequality is the F -> 0 case" | true through q = 1 + F^2 Lam4/Lam2 + O(F^4), which THEORY.md does not prove; see repair R2 |
| position weights | true, in fact exact at every g (the difference is a bounded function of x) |
| Hairer-Pavliotis citation | only the arXiv abstract page was read (the single web access of this review): 1D, small friction with long time, explicit diffusion coefficient. Their constant was not compared with Lam2 |
| list "what is and is not proved" | fair and correct |

## Gaps
BLOCKING: none.

REPAIRABLE
- R1. Analyticity of theta(k) at 0 and perturbation theory with the unbounded f = L/T ~ |p| are used silently. Repair (sketch, not worked out in full here): f^2 <= C(1 + p^2) and c/m -> 1 make k f form-small relative to -A_F with its Gaussian-type weight, the spectrum is discrete, Kato's theory applies.
- R2. The quadratic law q = 1 + F^2 Lam4/Lam2 linking the theorems is only numerical in the note. Repair: Cov_F(p, r) = d<r>_F/dF = F Cov_0(p^2, r) + O(F^3), with Cov_0(p^2, r) = (4/Z) int_0^inf p G dp, and psi' = F G/c + O(F^2) for p > 0; the exact formula (*) of Phase 1 then gives it term by term.
- R3. The equality cases of both theorems need the one-line arguments above.
- R4. "lam4 g^3 -> Lam4" and "Q >= 2 in the limit" inside the theorem statements are conditional on the reduction; say so there, not only in the closing list.

COSMETIC
- C1. r -> 0 at the separatrix excludes the constant potential.
- C2. "Asymptotic variance" here is half the variance rate, since Delta = lim g D_f.
- C3. The Lemma is not "the only place where one dimension is used": the reduction (energy plus direction as the only slow variables) uses it too.
- C4. "Position weights" needs a nonzero mean of w, and Q defined through entropy production.
- C5. THEORY.md is silent on the size of q; NOTE.md states a peak near F = 3 and the return towards 1 at large F, which I confirm (so K7 contradicts the note itself).

## Scripts (lowfric.py, lowfric_driven.py, k4.py read)
- No bug found that could fake agreement. The formulas coded are those of the text. mass_check and node_jump are genuine internal checks. The 1200-point midpoint rule for the trapped part and the 1e-7 energy cutoff are harmless at the quoted digits; my different quadrature reproduces them.
- lowfric.py and lowfric_driven.py use the same J, T, M_b construction, so their mutual agreement does not test it; my chain and quadrature do.
- k4.py uses another basis and route than my full solver; the K9 values at g = 0.1 and 0.0125 agree to 7 digits.
- NOTE.md table at g = 0.003125 (0.14323, 0.15873) is slightly unresolved: I get 0.143183, 0.158667 (M 80, N 1700). The effect on the note's extrapolation is small; no verdict changes.
- NOTE.md extrapolation at F = 2 (8.25 to 8.30 against 8.358) was limited by the range of g: with g = 0.003125 (Q/2 = 8.312652) and 0.00625 (8.277655) I get 8.346 and 8.360 (3 and 4 terms in sqrt g).
- In my out_phase2b.txt the last column is labelled v/F(2) but is that divided by g, and "g=0.1" in the heading of the weak-force test should read g = 0.5; corrected values are in out_fit_vF2.txt.

# PHASE 3
| claim | Phase 1 | final | basis |
|---|---|---|---|
| K1 | TRUE | TRUE | proof |
| K2 | TRUE | TRUE | derivation (reduced), chain, full dynamics |
| K3 | TRUE | TRUE for the reduced process; limit supported numerically | derivation, chain, full dynamics |
| K4 | TRUE | TRUE for the reduced process; bracketed sentence conditional on the limit | proof |
| K5 | TRUE | TRUE for the reduced process; limit supported numerically | two different proofs (mine, the note's), chain, full dynamics |
| K6 | TRUE | TRUE | derivation (R2) and numerics |
| K7 | FALSE | FALSE | q returns to 1 at large F, peak near F = 3 for cos x; full dynamics agrees; constant potential is a trivial counterexample |
| K8 | TRUE | TRUE with scaling factors wbar, wbar^2, wbar^4 | exact identity |
| K9 | TRUE | TRUE; order sqrt(g) is numerical | own spectral solver |

- Is Theorem 1 proved for the reduced process? YES (R1 and R3 are routine).
- Is Theorem 2 proved for the reduced process? YES (R3 only for the equality case).
- Is the reduced process the g -> 0 limit for the driven variance and the fourth cumulant? Strong numerical evidence, no proof. Free fits in sqrt(g) down to g = 0.003125 (cos x) give g^3 lam4 0.1398 to 0.1400 (formula 0.14007), Q/2 at F = 1 2.2606 to 2.2607 (2.26086), at F = 2 8.346 to 8.360 (8.358). For the second potential I saw only the trend down to g = 0.00625 and made no fit.
  A rigorous proof needs: (i) averaging with gluing at the separatrix for the driven process (Freidlin-Wentzell with an O(g) non-Hamiltonian drift); (ii) convergence of cumulants, not only in law, i.e. a spectral gap of order g for the generator and convergence of its principal tilted eigenvalue theta(g kappa)/g to that of A_F + kappa u, uniformly for complex kappa near 0 (Cauchy estimates then give all cumulants); (iii) uniform Gaussian moment bounds for the velocity; (iv) for the rate, a boundary-layer estimate of width sqrt(g).
Wed Dec 23 10:15:45 UTC 2026
