MODEL: Anthropic Claude Sonnet 5.6 (claude-sonnet-5-6) | extended thinking: on, effort setting 1.5 as shown to me | knowledge cutoff: October 2026 | tools: file read/write, Grep, Glob, Bash, PyMuPDF text extraction (no images rendered or opened; nothing posted or sent)

# Citation check

Page numbers below are PDF page numbers. Quotes are from extracted text, so maths symbols are retyped in ASCII.

## A. Hairer and Pavliotis, arXiv:0707.2352v1 (pages read: 1-26 of 26)

**A1. CONFIRMED.** p.6, eqs. (2.1a,b): dq = p dt, dp = -V'(q) dt - gamma p dt + sqrt(2 gamma/beta) dW. "a smooth periodic potential with period 1"; "standard one-dimensional Wiener process". No constant force appears in the system studied. (The sign-off "one particle": p.1 "a classical particle".)

**A2. CONFIRMED.** Prop. 3.3, p.11: "lim gamma->0 gamma D_gamma = D*, where D* is obtained by (2.5)". (2.5), p.9, is D* = -<pbar, L^-1 pbar>_beta, evaluated as (2.8), p.9: D* = (2/(beta Z_beta)) int_E0^inf e^{-beta z}/S(z) dz. p.10: "E0 is the energy of the vertex at which the two infinite edges join."

**A3. Definitions**
- Circle length: 1. p.6 "period 1"; p.8 "the size of the torus (which was set to 1)".
- T(z), p.6-7: density on the graph of Lebesgue measure dq dp pushed forward by H; "equal to the period of the orbit".
- S(z), p.7: S(z) = int_{H^-1(z)} p^2 l_z(dx), with l_z of mass T(z). So S is the time integral of p^2 over one orbit, i.e. int |p| dq over one period, NOT divided by the period. p.7 "S'(z) = T(z)" agrees. On an open edge (one sign of p) S(z) = int_0^1 sqrt(2(z - V)) dq.
- Z_beta, p.8: mu_beta(dz) = Z_beta^-1 e^{-beta z} T(z) dz is the push-forward of "Z_beta^-1 e^{-beta H(x)} lambda(dx) on M", M = T x R. So Z_beta = int e^{-beta H} dq dp (full phase space). Do not confuse it with Z = int_T e^{-beta V} dq of Sect. 4 (p.12).
- H = p^2/2 + V is not written out as a formula in the lines I read; it is implied by (2.1) and the Gaussian nu_beta (p.13).

**Verdict: with L = 1 the two expressions are the same number. With L != 1, the user's expression (with L^2) is right, and (2.8) read literally (no L^2) is L^2 times too small.** The paper states (2.8) for L = 1 only.

Conversion, beta = 1:
1. E0 = U = max V. The paper says "vertex at which the two infinite edges join"; that this is max V is my inference (above max V the level set is two open orbits).
2. S(E) = int_0^L sqrt(2(E - V)) dq = J(E) for E > U (one open orbit).
3. Z_beta = int_0^L e^{-V} dq * int e^{-p^2/2} dp = sqrt(2 pi) int_0^L e^{-V} dq = Z.
4. Length L changes the mean velocity on an open edge from 1/T to L/T (p.8 gives "size of the torus ... divided by the period"): pbar = +-L/T.
5. Solving A* g = pbar (p.9) then gives g = +-L / sqrt(beta S T), so D* = ||g||^2 = 2 * int_E0^inf L^2/(beta S T) * e^{-beta z} T/Z_beta dz = (2 L^2/(beta Z_beta)) int e^{-beta z}/S dz. At beta = 1: (2 L^2/Z) int_U^inf e^{-E}/J(E) dE. (My derivation, using the paper's formulas. In the extracted text the extent of the radical in the paper's g is not decidable.)
6. Check, V = 0: J = L sqrt(2E), Z = L sqrt(2 pi), int e^{-E}/sqrt(2E) dE = sqrt(pi/2). With L^2 the result is 1 (= free particle gamma D = 1/beta). Without L^2 it is 1/L^2.
7. The only length-l footnote (p.14) concerns formula (4.9), not (2.8): "formula (4.9) has to be multiplied by l^2".

**Error in the paper to avoid copying (my finding).** p.10 estimates Z_beta ~ int_0^inf e^{-beta z}/sqrt(2z) dz = sqrt(pi/(2 beta)) and concludes "D* ~ 2/beta" as beta -> 0. That counts only one of the two infinite edges: the full-phase-space value is sqrt(2 pi/beta) and D* ~ 1/beta. 2/beta would also contradict the paper's own bound D* <= Dbar <= 1/beta (Prop. 4.1 and p.12). Formula (2.8) with the p.8 Z_beta is unaffected. The large-beta statement on p.10 (Z_beta ~ T0/beta) does agree with the full phase-space Z_beta.

**A4.**
- Generator, eq. (2.3), p.7 (Theorem 2.1, credited to [FW99]): L v(z) = (1/(beta T(z))) d/dz( S(z) dv/dz ) - (S(z)/T(z)) dv/dz, "for z in the interior of the edges".
- Gluing condition, p.8, UNNUMBERED: sum_{k ~ z0} sigma(z0,k) lim_{z ->k z0} S(z) dv(z)/dz = 0, with sigma = 1 "if H(z) > H(z0)" on edge k, else -1. (Eq. (2.6), p.9, is a different condition, the one for the adjoint A*.)
- Multi-well: **yes**, general smooth periodic V. p.9: "two infinite edges and a number of finite ones"; pbar vanishes on the finite edges and so does the minimiser g.

**A5.**
- (i) Constant force / tilted potential at small friction: **NOT SEEN.** Only Remark 3.2, p.10, on the fixed-gamma CLT: "also valid when the force field in (1.1) is not the gradient".
- (ii) Higher cumulants, fourth cumulant, large deviations of displacement: **NOT SEEN.**
- (iii) Rate of gamma D_gamma -> D*: **no theorem or stated rate for D: NOT SEEN.** Nearby heuristic only, Remark 3.6, p.12: "the first corrector is not of order gamma, but expected to be of order gamma^1/2". This concerns the expansion of phi_gamma, not gamma D_gamma. Remark 6.8, p.22, mentions a boundary layer "of width sqrt(gamma)".

## B. Seifert, arXiv:2512.07772v1, 8 Dec 2025 (pages read: 1-18 of 18; references end at 154, Boxes 1-3 and Figs. 1-3 present)

**B1. CONFIRMED.** p.3, Sec. III.B.1, last lines: "In the one-dimensional case, numerical work38 indicates its validity in the long-time limit. However, a proof for this conjecture has not yet been found." "its" = the TUR (11) for underdamped Langevin dynamics. Ref. 38 is Fischer, Chun, Seifert, PRE 102, 012120 (2020), NOT 1712.01216. The passage itself does not mention a periodic potential or constant force.

**Everything else the review says on underdamped dynamics and the TUR**
- p.3: the TUR's stated assumption is Markovian dynamics "on discrete states or an overdamped Langevin dynamics".
- p.3 (violation): "For an underdamped Langevin dynamics in more than one-dimension it can be broken37." Ref. 37: Pietzonka, "Classical pendulum clocks break the thermodynamic uncertainty relation", PRL 128, 130606 (2022).
- p.4: the motor-efficiency application likewise assumes "discrete or overdamped continuous states".
- Conjectured free-diffusion bound: **NOT SEEN in the text.** It appears only as the title of refs. 38 and 153 (same paper): "Free diffusion bounds the precision of currents in underdamped dynamics".
- Proofs of modified underdamped bounds: **NOT SEEN.**
- Other underdamped mentions are not about the TUR: p.7 (boundary term for odd velocity events), Box 3 on p.16 (entropy production, eqs. 56-62), refs. 151-154.

## C. Fischer, Pietzonka, Seifert, arXiv:1712.01216v2, 9 Mar 2018 (pages read: 1-11 of 11)

Setup (p.2, eq. 1): m v' = -gamma v + Fext - V'(x) + noise, <eta eta> = 2 T gamma delta, V 2 pi R-periodic. Current J_T = time average of v; 2 D_eff = alpha''(0) = 1/I''(Js) (eqs. 30 and Sec. VII).

**C1. CONFIRMED (Sec. VII, p.9).** "Under which conditions the bound (59) holds for underdamped dynamics thus remains an open question." (59) is I(J) <= (sigma/4)(J/Js - 1)^2. "In the numerical case studies presented here, we have not seen any violation of (59)". Carry the limits with it:
- the checks are not extensive: cost "prohibits extensive numerical checks" (p.9); the numerics are for a cosine potential (Sec. V);
- p.9 says (59) does hold "in the linear response regime and in the absence of magnetic fields" (argued from a fluctuation relation, Ref. [32]);
- they think violation "seems likely" possible with a magnetic field.

**C2. CONFIRMED.** p.9, eqs. (60)-(63). Time-lapse trial density rho(x,v;c) = ps(x, v/(1+c))/(1+c) (60); J = (1+c) Js (61); I(J) <= I_TL(J) = A c^2 + O(c^4) (62), with A = (5/4) sigma + 3 gamma/m - (2 gamma/T)<v^2> + (1/(T gamma))<F(x)^2> (63), giving D_eff >= Js^2/(4A). "typically a much larger curvature" than (59); saturated neither at large force nor in linear response. Restated p.10 as "a different, typically weaker bound".
My check, V = 0: A = sigma/4 + gamma/m, above the sigma/4 of (59), so weaker.

**C3. Small friction: NOT SEEN** as a limit gamma -> 0 (no statement about D or the LDF there). What is derived for large mass (Sec. VI.D, pp.8-9):
- (53)-(56): trial density, Gaussian in v about vbar(x;E) = sqrt((2/m)(E - V(x) + V(0))), x-density proportional to 1/vbar; J(E) = 2 pi R / N(E).
- (57): an UPPER bound I(J(E)) <= I_M(J(E)) <= I_b(J(E)), for arbitrary mass, to be evaluated numerically.
- (58): lim_{m->inf} I(J) <= lim I_b(J) = (gamma/(4T)) (J - Fext/gamma)^2 = I_c(J), at J fixed. It is an inequality, not the limit of I.
- Numerical remark only: at m = 3, "I_c(J) already matches the tails of the LDF" (p.9). p.6: for large mass the LDF "becomes quadratic for large empirical currents with a pronounced plateau between 0" and Js.
- My inference, not in the paper: in dimensionless units large m at fixed gamma, V0, T is weak damping, but fixed J then means speeds far above the barrier speed sqrt(V0/m) (fast running motion). (58) therefore does not give the D* regime of source A.

## Bottom line
- No claim is flatly WRONG. A1, A2, A4 (multi-well: yes), B1, C1, C2: CONFIRMED. C3: large-mass upper bound confirmed; nothing on gamma -> 0.
- A3: PARTLY as a general-L identity: (2.8) is written for circle length 1; for length L it needs the factor L^2, and then equals the proposed expression (U = max V).
- Source A, p.10: "D* ~ 2/beta" at small beta is off by a factor 2 (should be 1/beta).
