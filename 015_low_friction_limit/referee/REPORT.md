MODEL: Anthropic Claude Opus 5.6 (claude-opus-5-6) | reasoning effort: NOT RECORDED | knowledge cutoff: October 2026 | tools: file reading, own Python code; no web, no agents. Same model family as the author.

# Referee report on 015 (PROOF.md version 1 of 2026-12-24, with Step 5)

## Verdicts on the brief
1. CONFIRMED. The proof holds; repairs R1 to R4 below must be written in.
2. CONFIRMED.
3. REFUTED. Correct: Theta_3 = 2 b(F) F + O(F^3), so Theta_3 = 2 b(0) F + O(F^2) in general, twice the claimed slope. The remainder is O(F^3) if b'(0) = 0
   (V with a reflection point, and c likewise; or the reduced process for any V). PROOF.md does not state claim 3, so nothing in it breaks.
4. CONFIRMED (Theorem B, with R2 and R5).
5. CONFIRMED: 0.632436 and 1.234605.
Theorem C (Step 5): CONFIRMED. The estimate E_F(psi) = O(F^-4) is a proof once a few lines are filled in; see its section.

## Stage 1 (own derivation and code, before reading the proof): stage1.md
Claim 3 in two lines: Theta = a z + b z^2 + c z^3 + ..., z = kappa^2 + F kappa; the kappa^3 coefficient is 2 b F + c F^3, while F Theta_2 - Theta_1 = b F^3.
Numbers: cos x, reduced, F = 0.1: Theta_3/F = 0.282666 against Theta_4(F=0) = 0.140070. Lopsided V (lop2) at g = 0.3, F = +0.02 / -0.02: Theta_3/F = 0.28206 / 0.28280,
Theta_4(F=0) = 0.14116: factor 2, and b'(0) is not 0.

## Numerics, own solvers
lop2 = cos x + 0.9 cos(2x+0.7): two unequal wells, two unequal barriers.
- Symmetry Theta(kappa) = Theta(-kappa-F), lop2, F = 1, kappa = 0.4: 0.23657638 both (g = 0.3), 0.1451759 both (g = 0.1).
- Limit, cos x, F = 1. Full dynamics at g = 0.04, 0.01, 0.0025, quadratic in sqrt(g) through the three points, against the reduced value:
  Theta_1 0.152181 / 0.152009; Theta_2 0.343951 / 0.343671; Theta_3 0.632094 / 0.632436; Theta_4 1.23076 / 1.23461. Within 0.05 to 0.3%.
- Limit, lop2, F = 1, same frictions: 0.04483 / 0.04452; 0.09211 / 0.09130; 0.15147 / 0.14968; 0.28755 / 0.28360. Within 0.7 to 1.4%; g = 0.0025 is not fully resolved (velocity tail 2e-4).
- THE AUTHOR'S FINE RUNS ARE NOT RESOLVED. At g = 0.0015625, F = 1 my code gives his 0.1651797 on his grid (96, 1300), but 0.1642950 with 3400 velocity modes (0.5% lower);
  at g = 0.003125: 0.1700181 on his grid (80, 900), 0.1695331 with 2400. The error is upward and grows as g falls. So the "1.3 to 2% too high" miss in PREDICTION.md is probably at least
  partly a grid error (I did not rerun his fits). Do not claim sqrt(g) ln g terms from these data: my resolved cos x data fit without them, which does not exclude them either.
- 008 Theorem 1 formula on lop2 (tree with one junction below the top one): Lam4 = 0.035367, direct perturbation series 0.035360; G(0) = Lam2 M_trap/2 to 7 digits; G >= 0.

## Stage 2: line by line
Sound as written: (G); the two citations; W; Lemma 1; Lemma 2; the recursion; the symmetry; the reduced form.
- Prop. 2.2 (density of C_c^infinity in H1hyp; for the torus the paper only says: cut off in v and mollify) and Prop. 3.8 (compact embedding in L2, "straightforward on T^d", sketched) say what is claimed.
  The paper itself (after eq. 1.10) says that the norm with v.grad_x f + b.grad_v f and weight e^{-W(x)}, W Lipschitz, is equivalent. Direct reason: V'Df is in L2, and e^{-V(x)} does not
  depend on v, so multiplying by it is an isomorphism of L2(H1) and of its dual. Harmless.
- (P): the pairing (Af,w) is continuous in the Hhyp norms and the identity holds for test functions, so Af only in the dual space is handled correctly.
- W: orbits are periodic off a null set (finitely many critical values), so Af = 0 means f = f(E, branch). Continuity through almost every x is right, also for lower junctions, equal maxima
  and inflection points.
- Step 0: the solvability condition for rho in H-1v is right: T f = rho is (1 - lambda R) f = R rho in L2; Fredholm asks (R rho, h) = (rho, R* h) = (rho, h)/lambda = 0. Jentzsch applies:
  R is compact, positive, irreducible, with the strictly positive eigenvector 1.
- Lemma 1: strong L2 convergence of w_n comes from (K), so |w0| = 1 survives; w0 >= 0 with zero mean is a contradiction. Weak-times-strong products only. Correct.
- Lemma 2: w_n -> 0 in L2 and Dw_n bounded give |Dw_n| -> 0, contradicting |w_n|+|Dw_n| = 1. (rho_n, f_n) is strong times weak. Correct.
- Uniqueness at infinity: int C^2 e^{E - O(sqrt E)}/J dE diverges, so C = 0. Correct, also for the incoming branch.
- 008: a_F is the form of -A_F. The Lemma, Theorem 1 and Theorem 2 use only J, T and enclosed weights, and the reduced process is symmetric under exchange of right and left, so several wells
  and lopsided V are covered. Strictness: the trapped atom has positive weight, r > 0 off it, so Cov_F > 0 for F > 0; at F = 0, G(0) = Lam2 M_trap/2 > 0. Holds for every nonconstant V.
- b_0(0) > 0 is available: Theta_4 at F = 0 converges to Lam4 (Theorem A) and equals b_g(0); Theorem 1 gives Lam4 > 0.

## Gaps
FATAL: none found.

REPAIRABLE (must be written in)
R1. Step 3, first sentence: "cumulants = Taylor coefficients of the principal eigenvalue" is asserted, not proved. Needed at fixed g: E e^{kY} = c(k) e^{t theta(k)} (1 + O(e^{-delta t})) uniformly
    for COMPLEX k near 0 (then Cauchy's formula gives the cumulants), and a condition on the initial law. Simplicity for the resolvent R does not by itself give a gap for the semigroup.
    Repair: with W = eps v^2/2, 0 < eps < 1, e^{-W} L e^{W} = g(eps + (eps^2 - eps) v^2) + eps v (gF - V') <= -c v^2 + C, and v = o(v^2): the multiplicative drift condition, sublevel sets compact
    in (x,v), strictly positive smooth density. This gives the statement for initial laws with int e^{eps v^2/2} finite (standard; Kontoyiannis and Meyn are the names I recall, not looked up).
    Eigenfunction derivatives solve the same Poisson equations, so the coefficients are the Theta_n of the recursion.
R2. Step 4, "a Neumann series shows": the solvability condition (rho, h_F) = 0 moves with F, so Lemma 2 cannot be perturbed directly. Repair: use the bordered operator B_F f = T_F f + (f,1) 1.
    For any rho put c = (rho,h); then f = f' + c with T f' = rho - c 1, (f',1) = 0, so B_F^{-1}: H-1v -> H1v is bounded uniformly in g < g0, F in B (|h| in H1v is bounded by Lemma 1).
    B_{F+delta} = B_F - delta D is then invertible for |delta| < delta0. h_{F+delta} = (B*)^{-1} 1 with the same bound by duality; phi_n = B^{-1}(right side). Holomorphy and uniform bounds follow.
    Take B = [-F2-1, F2+1], so that 0 and F2 are interior.
R3. Step 0: "R is the resolvent of the process" needs the variational R on L2(mu) to be int e^{-lambda t} P_t dt. Repair: for bounded smooth data the probabilistic resolvent is bounded and smooth
    and solves the equation; testing with chi(v/M)^2 u puts Du in L2(mu); uniqueness by (P) finishes.
R4. (S) near F = 0: needs joint analyticity of Theta in (kappa, F) at (0,0), then invariance under kappa -> -kappa-F gives Theta = G(z, F) with G analytic. Simple-eigenvalue perturbation in both
    variables (kappa v and F D are relatively bounded, by (G)). One sentence.

COSMETIC
R5. Theorem B(i) divides by <v>: say that Theta_1(0) = 0 (symmetry) and (iii) give Theta_1 > 0 for F > 0.
R6. Vitali is applied to sequences g_n -> 0; the full limit follows because the limit is unique.
R7. The numerics: see the grid error above.

## Step 5: friction g c(x), Theorem C
Noise convention: right. The noise amplitude sqrt(2 g c(x)) depends on x only and acts on v, so Ito and Stratonovich agree; the v-part is -g D* c D and e^{-H} is stationary at F = 0.
The entropy production rate is f <v>, so Q = 2 f D/<v> is the right product.
Chain, Steps 0 to 4: survives. (Tf,f) = (c Df,Df) - F(Df,f), and c commutes with D and R. Changes to state: lambda > F^2/(2 min c) + 1 in Step 0; |Dh| <= |F||h|/min c in Lemma 1; strong
convergence in the norm (c Df,Df)^(1/2), equivalent to |Df|; the junction rule and the reduced equation with J_c, min c <= J_c/J <= max c, so the C = 0 argument stands. "Word for word" is slightly
too strong. Numerical check of (S) at g = 0.3 with the c below: b(+-0.05) = 0.18569, 0.18633, Theta_4(0) = 0.18580. Theorem B is NOT claimed for c(x), rightly.
Identity: -A_F p = f - F r with r = L^2/(T J_c) re-derived; the process stays reversible; my Delta, computed from the flux of f - Lam1 without the identity, converges to it as the mesh is refined
(F = 10: 0.98389, 0.98384 on two meshes against 0.98380).
Expansions of J_c, T, r, p: right. E = (p-kappa)^2/2 + <cV> + O(p^-2), so the main peak is Gaussian with centre F + kappa, width 1; dr/dp = -2a/p^3 + O(p^-4), so
Cov_F(p,r) = -2a/F^3 + O(F^-4). Size and sign right.
E_F(psi): no spectral gap of the whole process is used or needed, and none is claimed. The flux is explicit, so only a Hardy (Muckenhoupt) inequality on the peak is needed. That suffices. Checked:
 (1) p > F/2. Split at the median m. Beyond m the flux is F int_p^inf s dn (s = r - <r>). Between F/2 and m it is Phi(F/2) - F int_{F/2}^p s dn. Hardy with weights comparable to a unit Gaussian,
     constants independent of F: contribution <= C F^2 int s^2 dn + 2 Phi(F/2)^2 int_{F/2}^m dp/k. First term O(F^-4), because s = O(F^-3)(1+|p-F|) + O(F^-4). Second: |Phi| <= C F M(F/2),
     M <= C(1+F) k(F/2), and int dp/k <= C/k(F/2): exponentially small. The text says this too briefly, but it is a proof.
 (2) k increases on (0,F/2) because k'/k = F - J_c/L > 0 there for large F; 1/r is integrable at the separatrix (int T dE is finite), so M <= C(1+F)k. Right.
 (3) Left branch: M <= C k. Trapped edges: M_b <= C J, J_c >= (min c) J, also above lower junctions and for degenerate minima, since int T dE = J. Right.
Gaps, all COSMETIC: (a) |k psi'| <= 2F M should be F M/min c (r <= 1/min c, not 1). (b) "Everything else has weight O(exp(-F^2/4))" is not right for the cut at F/2: the weight of p < F/2 is
exp(-F^2/8 + O(F)), and the O(F) in the exponent (from kappa) is also missing in (2). Harmless. (c) State the median split and the bound on the boundary term.
Conclusion: q = 1 - 4a/F^2 + O(F^-3) is proved. In fact E_F(psi) = 4a^2/F^4 to leading order (psi = -(2a/F^2)(p - mean) on the peak).

Test, V = lop2, c = 1 + 0.5 cos x + 0.35 cos(2x+0.5) (min 0.449, a = 0.404360; not in the part of note 009 I read).
Reduced process, q from the identity, mesh change below 1e-4 in q (F = 5: 1e-3):
| F | q reduced | 1-4a/F^2 | Cov F^3/(-2a) | E_F(psi) F^4 (4a^2 = 0.6540) | trapped part of E_F(psi) |
|---|---|---|---|---|---|
| 5 | 14.0846 | 0.93530 | -14.80 | 7455 | 6.6 |
| 6 | 1.33869 | 0.95507 | 0.195 | 455 | 0.22 |
| 7 | 0.971126 | 0.966991 | 0.9955 | 8.99 | 2.4e-3 |
| 8 | 0.974795 | 0.974727 | 1.0108 | 0.7389 | 8.9e-6 |
| 10 | 0.983801 | 0.983826 | 1.0098 | 0.6797 | 5.8e-12 |
| 14 | 0.991733 | 0.991748 | 1.0060 | 0.6683 | 1e-29 |
| 20 | 0.995952 | 0.995956 | 1.0031 | 0.6613 | 3e-69 |
| 28 | 0.997936 | 0.997937 | 1.0017 | 0.6580 | 1e-146 |
Control c = 1: q = 1.000869 (F = 10), 1.000047 (F = 20): above 1.
Full dynamics (Hermite functions centred at v = F; all printed digits equal on both grids):
| g | F | Q/2 | grids (x modes, v modes) | last 10 v modes, fine grid |
|---|---|---|---|---|
| 0.2 | 8 | 0.9750891 | (24,200), (36,400) | 1e-15 |
| 0.1 | 8 | 0.9749083 | (32,400), (48,700) | 3e-13 |
| 0.05 | 8 | 0.9748389 | (48,700), (64,1100) | 5e-11 |
| 0.1 | 10 | 0.9838735 | (32,400), (48,700) | 4e-15 |
| 0.1 | 7 | 0.9675647 | (40,600) only | 1e-11 |
Q/2 < 1, moving to the reduced 0.974795 at F = 8. The violation is real at resolved friction.
"F large enough" matters: at F = 5, g = 0.1 the full dynamics has Q/2 = 2.159 (giant diffusion between locked and running states); the reduced value is 14.08.

## Not checked
Prior art; the paper's Theorem 1.4 (used inside Prop. 3.8) beyond its statement; the names given in R1; note 009's zero-force result for c(x); note 009 beyond the first part of its NOTE.md.
Code and outputs, this folder: ref_reduced.py, ref_cos_exact.py, ref_full.py, ref_block.py, ref_more.py, ref_thm1.py, ref_step5.py, ref_sym_c.py; red_*, full_*, more_*, s5_*, t5_*, u_*, w_*.
Superseded: red_cos.txt (rounding; use red_cos_exact.txt), s5_2.txt (cancellation in the flux; use t5_1.txt, t5_2.txt).
ref_block.py was extended between runs: s5_3 and s5_4 were made with the version without the velocity centre (its last argument).

## Second round (PROOF.md version 2 and README_DRAFT.md of the same day)

### 1. Changes in PROOF.md
Lemma 3: the argument is right. Proposition 6.9 says what is claimed (compact embedding for I x U, U a bounded C1 domain; an interval in d = 1); the paper omits its proof ("very similar" to 3.8).
Checked: energy bound; |P_1 f| <= C |P_s f|, so f -> u compact gives P_1 compact; positive kernel and P_1 1 = 1 give the gap; the map "solution with zero data and source v u" is bounded on
L2((0,1);H1v), so the series converges for small complex k; t = n + s with s in [0,1]; taking the logarithm and Cauchy's formula. The initial-law condition is stated.
 S1 (small, must be added). SIGN. The paper's space bounds d_t f + v d_x f; the backward equation bounds (d_t - A) u, that is d_t u - v d_x u. Apply 6.9 to u(t,x,-v). The Gaussian weight and the
    norms do not change. Also say that V' Du is in L2, as in (P).
 S2 (cosmetic). The lifting is right but not needed: restrict u to one period as an interval.
 S3 (cosmetic, one line). To identify the coefficients with the recursion, the eigenfunction must be in H1v: phi = e^{-t theta} P_t^k phi for all t in (0,1), and P_t^k maps L2(mu) into
    L2((0,1);H1v), so phi(k) is analytic with values in H1v.
 S4 (cosmetic). For complex k Feynman-Kac follows term by term, dominated by the same series with |v| and |k|.
Bordered operator: right. (f'+c,1) = c and (1,h) = 1 give B(f'+c) = rho; injective: pairing with h gives (f,1) = 0, so Tf = 0 and f = 0.
Joint analyticity: right at F = 0, the only place it is needed. "Near (0, F)" should be "near (0,0)": for F not 0 the map kappa -> -kappa-F leaves a neighbourhood of kappa = 0. (F D needs the same
 Duhamel argument as kappa v; say so.)
Theorem B: no problem found. Step 5 edits: no problem found.
Credits: S5 (FALSE as written). "Not found in 45 requests: ... Theorem C". priorart/REPORT.md covers R1 to R3 only and never searched for position-dependent friction. The only search on that is note 009's
 (40 requests, one relevant chapter unread). Say that, or search.

### 2. README_DRAFT.md
 D1 FALSE. "at g = 0.0044 to 0.025": the table is the row "degree 3, 4 smallest g" of out_extrap2.txt, that is g = 0.0044 to 0.0125 (four points, four coefficients: an interpolation).
    Fix the range and add "with 6 points, up to g = 0.025, the values move by at most 0.03%". Also say that this window was chosen after the first miss.
 D2 WRONG WORDING. "missed its own 1% target by up to 2%": the results were 1.3 to 2.0% too high against a target of about 1%. "The grids were too coarse" is supported: I fitted the resolved data over the
    FIRST window (g = 0.00625 to 0.1; ref_window.py): cubic -0.08, -0.06, +0.13, +0.43%; quartic within 0.09%. This replaces my "at least partly" of round one: the grid was the cause.
 D3 TOO STRONG. Heading B "the relation holds": only for friction below g0(V,F2) and forces up to g F2. Write "holds at low friction". Heading C: "can fail at low friction".
 D4 UNCLEAR, important. F is never defined, and "every force 0 < F <= F2" reads as the physical force. Say: the force is g F, F = force/friction, so the force goes to zero with the friction.
 D5 TOO STRONG. "with no spectral gap": Lemma 3 uses a gap at each fixed g. Write "no spectral gap that is uniform in the friction".
 D6 INACCURATE. "the energy identity bounds the velocity derivative of every function": it bounds it by the size of the function; the size is bounded by the contradiction argument. And the compactness theorem
    does not force limits to be constant along orbits: the equation does (A f_n -> 0); compactness makes the convergence strong.
 D7 INACCURATE. "whose value at 0 is the fourth cumulant": it is g^3 times the fourth cumulant RATE at zero force divided by 24. In A write "long-time cumulant per unit time". In the table say
    that coefficient n is the scaled rate divided by n!.
 D8 FALSE. "about three pages": 3,500 words, about seven pages.
 D9 "The uncertainty relation says Q >= 2": add that this is proved for overdamped motion and only conjectured for a particle with inertia at constant friction; otherwise C reads as breaking a theorem.
 D10 UNCLEAR. "one half of a step in 009": say "and makes the low-friction, strong-drive violation of 009 (A3) a statement about the full dynamics". "marked as 'only checked numerically'" is not a verbatim quote
    in the working files (they say "checked numerically only"); drop the quotation marks or check the public copy.
 D11 MISSING. Theorem C has a check and the README does not report it: V = cos x + 0.4 sin 2x, c = 1 + 0.6 cos x + 0.3 sin 2x, F = 8: Q/2 = 0.97700, 0.97706, 0.97710, 0.97712 at g = 0.1, 0.05, 0.025, 0.0125
    (formula 0.97750); opposite sign of the modulation: 1.02703 at g = 0.05 (c_*.txt; two grids agree). State "c smooth" and name the compactness paper (arXiv:1902.04037) in "How".
 D12 MISSING. For small F the limits of <v> and g D are close to a corollary of known work (Credits); the last section mentions only g D at zero force.
No problem found: statements A, B and C themselves (apart from the wording above); the reduced-process column; the "not peer reviewed" lines; "PREDICTION.md records this, and a wrong guess"; g0 not explicit.
Not checked: the public copies of 008 and 009, and note 010.
