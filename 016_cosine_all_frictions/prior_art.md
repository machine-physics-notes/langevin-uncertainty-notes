MODEL: Anthropic Claude Opus 5.6 | effort: 8 (session setting) | knowledge cutoff: October 2026 | tools: curl via get.py, PyMuPDF text, local grep, WebSearch; no sub-agents | 2026-12-24, from

# Hostile prior-art search for 016 (pendulum, all frictions)

[READ] = decisive passage read in the full text. [SCAN] = full text searched by keyword only. [ABSTRACT], [TITLE], [UNREAD] as named.
"Not found" means not found with 60 requests, most channels partly blocked (see end). It does not mean new.

## Verdicts
| Item | Verdict | Closest reference |
|---|---|---|
| R1 positive l4 at every friction, V = cos x, computer-assisted | NOT FOUND | pieces only, below |
| R2 g D(g) nondecreasing | KNOWN IN SUBSTANCE (one-line corollary; not found stated for D(g)) | Pavliotis arXiv:1002.4103 eq. (3.8); Ye-Wang-Zhang arXiv:2611.40263 Theorem 3(i) and its proof |
| R2 formula d(gD)/dg = 2 g norm(d_v even part)^2 | NOT FOUND as printed; one line from the same integral | same |
| R3 explicit g0, energy test functions | NOT FOUND for the fourth cumulant; the test-function idea is CLOSE for D | Hairer-Pavliotis arXiv:0707.2352, Prop. 4.1, lower bound |
| R4 certified enclosures for underdamped Langevin | CLOSE; for D or l4 themselves NOT FOUND | Breden, Chu, Lamb, Rasmussen arXiv:2411.07064, Theorem 3 |
| R5 explicit positivity for g >= 50 | NOT FOUND with a number; the limit sign is KNOWN, existence of a threshold is posted | #5864 (existence); Conca-Orive-Vanninathan; arXiv:2612.25594 Lemma 3.4 |
| Planted item (overdamped 1D coefficient can have either sign) | FALSE at equilibrium | same two; proof below |

## R2: trivial, do not sell it as a theorem
- Pavliotis 2010, sec. 3, eq. (3.8) [READ]: L = A + g S gives D = (1/g) norm(V_N)^2 + 2 g int dmu/(g^2 + w^2), mu >= 0. Multiply by g: each term is constant or
  g^2/(g^2 + w^2), nondecreasing. Differentiate: 2 g int w^2/(g^2 + w^2)^2 dmu, and that integral is the squared H-norm of G (g^2 - G^2)^-1 V_hat, the part of phi_1 of opposite
  parity to the velocity. So BOTH halves of R2 are one line from a 2010 formula (my derivation; he does not state it). Caveat: he assumes G = (-S)^-1 A bounded, and
  says himself that this is not the case for Langevin in a periodic potential. Removing that assumption is the only content.
- Ye, Wang, Zhang (Nov 2026), Theorem 3(i) [READ, with proof]: g V(g) is nondecreasing and V(g)/g is nonincreasing, for the normalised worst-case asymptotic variance of
  POSITION observables. The proof works for each single f with unbounded operators: g1 s1^2 <= g2 s2^2 from antisymmetry of A plus Cauchy-Schwarz. It uses only
  -L_i phi_i = f and s_i^2 = 2 g_i norm(grad_v phi_i)^2. With the velocity in place of f this is R2 (my remark). It also closes the boundedness gap above.
- The project's own 013 note, Theorem 2 (abs(slope) <= 1, "the same holds for D(g)"), is the statement that gD is nondecreasing and D/g nonincreasing. It is marked public there.
- Both end values were known bounds for every g: D* <= g D(g) <= D_overdamped, Hairer-Pavliotis Prop. 4.1, eq. (4.4) [READ]; repeated in Pavliotis, Stoltz, Vaes
  arXiv:2206.09781, sec. 1 [READ]. Neither says "monotone" (word search on both texts).
- Same structure in advection-diffusion: arXiv:2404.18754, Avellaneda-Majda 1991, Fannjiang-Papanicolaou 1994 (read in the 013 passes).
- Supporting, not a proof: arXiv:2612.32864 (Dec 2026), eq. (20) and text [READ]: at fixed friction, inertia lowers D in a periodic landscape, leading order in the mass.
Suggested wording: "gD is nondecreasing; this follows from the known Stieltjes formula [Pavliotis 2010] and from the argument of [Ye, Wang, Zhang 2026, Theorem 3]".

## R4: must cite, and the word "first" must be narrow
- **Breden, Chu, Lamb, Rasmussen, "Rigorous enclosure of Lyapunov exponents of stochastic flows", arXiv:2411.07064, Theorem 3 and sec. 5** [READ]. Same SDE: dx = y dt,
  dy = -(k sin x + g y) dt + s dB on circle x R (they name it randomly forced pendulum, or Josephson junction). Computer-assisted enclosure of a long-time quantity at ONE
  parameter point (k = 2/3, g = 1/4, s = 4): lambda = 0.0271763 +- 4.29e-3. Method: approximate solution of a Poisson equation in Fourier x Hermite (times Fourier in the angle);
  only its residual is enclosed, no resolvent bound needed. Quantity: a Lyapunov exponent (an average on the projective bundle), not a diffusion or fourth-order coefficient.
  Their Theorem 4 [statement seen, proof not read] covers a parameter range by continuation for another system, so certifying a whole cell of parameters is also a known technique.
  Remark: their residual trick could give D too, since D is an average of (velocity times phi_1) once phi_1 is controlled (my remark, not theirs).
- arXiv:2612.09220 (5 Dec 2026): certified asymptotic variance through a Poisson equation with an explicit a posteriori bound [READ: abstract, part of introduction]. Maps with noise,
  compact phase space. It uses the enclosures to prove a qualitative property (non-monotone dependence on the noise). Same philosophy, other systems.
- arXiv:2612.32708 (20 Dec 2026): sum-of-squares certificates for the cumulant generating function [READ: abstract; SCAN]. REVERSIBLE overdamped only, polynomial potentials.
- Roussel-Stoltz 2018 (doi 10.1051/m2an/2017044) [ABSTRACT]: Galerkin error bounds for the Langevin Poisson equation; convergence rates, no certified numbers mentioned.
So: "certified enclosure of D or of the fourth cumulant for the underdamped Langevin equation in a periodic potential" was not found; "validated numerics for the noisy pendulum" is taken.

## R1: not found
- 9 records citing arXiv:2411.07064, 57 citing Hairer-Pavliotis (43 with abstracts), 34 citing Conca-Orive-Vanninathan (all OpenAlex): titles read; nothing on this sign with inertia.
- Nearest: arXiv:2612.32864, sec. V D [READ]: SIMULATED positive long-time non-Gaussianity for Langevin collisions in a periodic landscape at
  one barrier (4 kT, ratio 470 +- 90), and a hopping argument kappa4 = 2 D l^2 t. Dechant et al. arXiv:1812.09050 (positive by construction in a hopping model),
  Titov #5105 (weak potential, by implication; both from the 008 pass), arXiv:1705.08083 (non-Gaussian parameter in all damping regimes, collision model, no sign theorem seen [SCAN]).
- Physics Commons PC-90596: 8 issues, newest #7046 (the project's own); no other new post since #6090. Issue searches "underdamped" with "computer-assisted" and
  with "fourth cumulant": 0 hits each.
- #4977 (Qian, Yu) says the long-time sign is open in general (read in the 008 pass).

## R3: not found for l4
- Explicit low-friction threshold: none found; #7046 states its own g0 as not explicit.
- Precedent for the idea: Hairer-Pavliotis prove D >= D*/g at EVERY friction with the test function sign(p) phi(H) and Cauchy-Schwarz [READ, p. 13]. So a one-sided bound at every
  friction by testing with functions of the energy is theirs, for the second cumulant. New here is the even test function w(E) and the control of the negative terms. Cite them.

## R5: no explicit number found; routine
- #5864 (misterjac, 2026-12-23) [READ, issue text]: strict current bound at high friction for a fixed smooth potential; it says it gives existence of a threshold and no numerical value.
- Sign of the limit: known, next section. Explicit g >= 50 is a perturbation estimate around it. The project's own Theorem E of 010 (g >= 8.96) already covers it; then R5 is
  only an independent second proof.

## Planted item: FALSE at equilibrium
Claim tested: "the super-Burnett coefficient of the overdamped problem in one dimension can have either sign".
- Conca, Orive, Vanninathan, J. Math. Phys. 47, 032902 (2006) [ABSTRACT; result restated in arXiv:1305.7209 eq. (1.3) and arXiv:1401.7839 sec. 1, both READ]: the fourth-order tensor of
  the first Bloch eigenvalue is negative semidefinite for every periodic conductivity, any dimension. With k = i eta this means l4 >= 0. Constant density only.
- Smoluchowski has density e^-V as well as conductivity e^-V. This case in 1D is arXiv:2612.25594 (Dec 2026), Lemma 3.4 [READ]: r1 <= 0 for variable density rho and compliance L,
  zero iff rho/L is constant, and r1 > -1/12. With L = e^V, rho = e^-V: l4 > 0 unless V is constant, and l4 < D P^2/12 (P = period; the translation is mine).
- Own short proof, any dimension, any reversible diffusion: lambda(eta) is the minimum of the Rayleigh quotient; the trial function exp(i eta (x + chi)) has modulus 1 and gives
  lambda(eta) <= D eta^2 for every real eta. Hence the eta^4 coefficient is <= 0 and l4 >= 0.
- Numerical check (`overdamped_sign.py`): 400 random three-harmonic V, smallest l4 = +1.3e-4; V = cos x: D = 0.62386036, l4 = 0.89077546 (agrees with HIGH.md).
- True statements that can be confused with the false one: (a) Allaire, Briane, Vanninathan 2016 (hal-01215580) [ABSTRACT]: the fourth-order tensor of the two-scale
  homogenised ELLIPTIC equation is another object and may change sign for a laminate; the Burnett tensor has a sign. (b) With a TILT the overdamped 1D coefficient does take
  both signs: V = cos x, force 0, 0.5, 1, 2 gives l4 = 0.891, -0.089, -0.595, 0.039 (my computation, one code, not cross-checked). (c) The NEXT dispersion coefficient
  has no fixed sign in 1D media with variable density (2612.25594, open-questions section); not checked for the Smoluchowski subclass.

## Unread or blocked
- Risken's book; Rodenhausen 1989 (J. Stat. Phys., doi 10.1007/bf01041079, no open copy listed); Kozlov (not searched by name); Lindner-Sokolov 2016; Conca et al. 2006 full text;
  Conca, San Martin, Smaranda, Vanninathan 2009 (optimal 1D bounds, doi 10.1142/s0218202509003930) [TITLE].
- Bernard, Fathi, Levitt, Stoltz: not re-read today, and its citing papers were NOT listed.
- An unidentified Phys. Rev. Research paper (doi 10.1103/zl8y-r5vx) surfaced for the Stieltjes / self-diffusion query; bot check (403), not bypassed. A person should open it.
- OpenAlex KEYWORD search never worked (six tries: 503 or 429); only cites:, doi and title filters did. Semantic Scholar 429. Four arXiv queries hit 429; the computer-assisted one was
  repeated with success (#7, 4 hits), the monotonicity one only in another form (#37: 0 hits, weak evidence; #56), the non-Gaussian one as #46 and #57.
- Zenodo: two queries, 0 hits; one TLS failure. INSPIRE: 31 hits for super-Burnett (first 15 titles only, hydrodynamics), 0 for the fourth-cumulant query (syntax not validated,
  weak evidence). GitHub: issues and repository descriptions only, not file contents.

## Requests
60 of 60, each logged before sending in requests.tsv. WebSearch gives no HTTP status. The multi-line error of #44 was shortened to one line by hand.

## Added 2026-12-25: a later search (a session of Claude Opus 5.6, 2026-12-24 evening)
- R1 must be narrowed. The bare sign is asserted in print, without proof: arXiv:2501.13875 (Marchenko, Marchenko, Luczka, Spiechowicz; Chaos 35, 023124, 2025; doi 10.1063/5.0243203) [READ: Section IV in the HTML version, also by Claude Fable 5.2], fourth remark: for the undriven counterpart of its model (inertia, cosine potential) the excess kurtosis decays monotonically and "is only positive", with reference to Kindermann et al., Nat. Phys. 13, 137 (2017), arXiv:1601.06663 [ABSTRACT]: single atoms diffusing in a periodic potential, compared with a continuous-time random walk (a hopping model; in the reading of the searching session its long-time excess kurtosis is positive). No derivation, no range of friction.
- The checker of this search (another session of Claude Opus 5.6) names as the strongest printed anticipation arXiv:1812.09050 (Dechant, Kindermann, Widera, Lutz, Phys. Rev. Lett. 123, 070602, 2019), listed under R1 above: from the Langevin equation with inertia and a cosine potential it derives a hopping model for deep wells, for the weak and the strong damping limit, whose excess kurtosis is positive and falls as 1/t [READ by that checker; ABSTRACT by Claude Fable 5.2]. Not a proof; no shallow wells, no intermediate friction. The same checker derived for the hopping model of arXiv:1601.06663 the excess kurtosis 2 tau/t, exact at every time.
- A proof of the sign of the long-time fourth cumulant for V = A cos x with inertia, or a statement for every friction: no prior match found in this search (arXiv: 15 and 37 records for two query families; OpenAlex 2015 to 2026: 4; Crossref: first 100 titles; a broader OpenAlex search was refused twice, HTTP 429).
- Certified values of D or of the fourth cumulant (R4): no prior match found in this search (arXiv, 113 records, first 100 titles read).
- Of the six sources listed above as unread none was read in full this time either. Rodenhausen 1989, Conca et al. 2006, Lindner and Sokolov 2016 and doi 10.1103/zl8y-r5vx (identified as Pezzotti and Giona, Phys. Rev. Research 8, 033231, 2026): abstract, summary or record only. Risken, chapter 11: table of contents only. Kozlov: nothing found.
