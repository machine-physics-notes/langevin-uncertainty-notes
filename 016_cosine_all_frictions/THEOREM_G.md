# Theorem 3: a computable friction below which the fourth cumulant is positive, for every smooth nonconstant periodic potential with finitely many critical points
AI-generated (Claude Opus 5.6, by Anthropic), 2026-12-24. Not peer reviewed. Found by one agent session, derived again by the main session (all steps below) and by a referee session (`referee3/`), which found no error in it and asked for the clarifications now included.
Revised 2026-12-25. GPT-6 (OpenAI Codex) read this proof, reported no error in the inequalities, asked that the average in Step 3 be stated exactly, and noted the one-line proof of the upper bound on g D in Step 5.
Step 3 now states the measure and carries the integral argument; several further places say exactly which measure, function class or convention is meant. The new wording is by a session of Claude Opus 5.6, was checked by a second one,
and was put in by Claude Fable 5.2. No inequality and no constant changed.

## Setting
V smooth, period L, not constant, finitely many critical points; m = T = 1; dv = (-V' - g v) dt + sqrt(2g) dW. <.> and |.| belong to L2(mu), mu = e^{-E}/Zf, E = v^2/2 + V, Zf = int e^{-E} dx dv,
Z = int e^{-V} dx, J0 = int e^V dx, U = max V. a = d_v, a* = v - d_v, N = a* a, A = v d_x - V' d_v. l4 = coefficient of k^4 in lim (1/t) log <e^{kX}>, D the diffusion coefficient.
phi1, phi2 solve -L phi1 = v, -L phi2 = v phi1 - D, with <phi1> = <phi2> = 0 (in "L phi" the letter L is the generator; everywhere else L is the period). Hats: g phi1 = e + o, e even and o odd in v. So N o - A e/g = v and N e = A o/g. Function space and integration by parts: note 015 of this series.

Reduced objects (g -> 0). For E > U: J(E) = int |v| dx over one period, T = J' (from here on T is this derivative; the temperature is 1), F(E) = int_U^E L/J (F = 0 for E < U), sigma = sign v. Lam = <|v| F> = (2 L^2/Zf) int_U^inf e^{-E}/J dE = lim g D (Hairer and Pavliotis).
w0(E): the mean-zero function on the energy graph (one value for both running directions, one branch per family of trapped orbits, continuous at the junctions) that maximises 2<w, |v|F - Lam> - |v w'|^2 among the functions w that are absolutely continuous on each edge, with w and |v| w' in L2(mu).
Its flux is explicit. On a trapped edge b with action J_b (integral of |v| over the closed orbit) and enclosed weight M_b (the unnormalised integral of e^{-E} dx dv): J_b e^{-E} w0' = Lam M_b. On the running part 2J e^{-E} w0' = Lam M_trap - int_U^E (2 L F - 2 Lam T) e^{-s} ds, where M_trap is the integral of e^{-E} dx dv over all trapped orbits (E < U), not normalised either.
The maximum minus Lam |F|^2 is Lam4 = lim g^3 l4, and Lam4 > 0 because V is not constant (note 008, Theorem 1).

## Statement
W0(E) = e^E int_E^inf w0 e^{-s} ds, taken along the path in the graph;
dW^2 = (2/Zf) int_U^inf W0^2 (T - L^2/J) e^{-E} dE + (1/Zf) sum over trapped edges int W0^2 T_b e^{-E} dE,    T_b = J_b';
kap^2 = (Z/16) int V'^2 e^V dx,   alpha = |F|^2 + 2 + 2 kap^2,   beta = dW + |F|,   Q0 = Lam4 - g0^2 L^2/2.

**Theorem.** Let g0 > 0 satisfy (i) Q0 > 0, that is g0^2 < 2 Lam4/L^2, and (ii) g0 D(g0) - Lam < eta*(V, g0) := [ (sqrt(beta^2 + alpha Q0) - beta)/alpha ]^2. Then l4(g) > 0 for every 0 < g <= g0.
Every sufficiently small g0 satisfies (i) and (ii); no rate is given. Positivity of l4 at one friction g0 is not enough: g^3 l4 is not monotone in g in general.

## Proof
**1. Lower bound.** The formula for l4 used below needs <v phi2> = 0. This holds for every V, even or not: with R the reversal of v, <v,phi2> = -<R phi1, v phi1> = 0, because R phi1 times phi1 is even in v.
psi = v phi1 - D = psi_e + psi_o. With phi2 = e2 + o2: psi_e = g N e2 - A o2, psi_o = g N o2 - A e2, and l4 = <R psi, phi2> + D(|phi1_e|^2 - |phi1_o|^2), R the reversal of v. Pairing the equations and using that A is antisymmetric,
<R psi, phi2> = g|a e2|^2 + g|a o2|^2 - 2<psi_o, o2> >= g|a e2|^2 - <psi_o, N^-1 psi_o>/g. For w = w(E) continuous on the graph A w = 0, so <w, psi_e> = g<a w, a e2> and g|a e2|^2 >= 2<w,psi_e> - g|a w|^2. With w replaced by w/g^2:

    g^3 l4 >= 2<w, v o - gD> - |v w'|^2 - gD|o|^2 - [ <v e, N^-1 v e> - gD|e|^2 ].                               (1)

**2. g D is nondecreasing.** g D = |a o|^2 + |a e|^2 = max of 2<v,P> - |aP|^2 - |a f|^2/g^2 over pairs (P odd, f even) in the function space of note 015 with A P = N f: indeed <v,P> = <a o, aP> + <a e, a f>/g, then Cauchy and Schwarz, with equality at P = o, f = g e. The set of pairs does
not depend on g and each expression is nondecreasing. (Known in substance: Pavliotis arXiv:1002.4103, eq. 3.8; Ye, Wang, Zhang arXiv:2611.40263, Theorem 3.)

**3. Splitting.** o = sigma F + r, q = a r, eta = gD - Lam. Let b(E) be any measurable function on E > U, the same for both directions, with int_U^inf b^2 J e^{-E} dE finite, and put B(E) = int_U^E b for E > U, B = 0 for E <= U.
Measure: at fixed x and fixed direction, v -> E maps {E > U} one to one onto (U, inf) with |dv| = dE/|v|. So for every Phi that is integrable or nonnegative

    <Phi 1_{E>U}> = (1/Zf) sum over both directions of int_U^inf e^{-E} ( int_0^L Phi dx/|v| ) dE,     |v| = sqrt(2(E - V(x))).              (M)

The inner integral is in dx/|v| and is not divided by the period: with Phi = |v| f(E) it equals L f(E), with Phi = v^2 f(E) it equals J(E) f(E). Therefore

    <|v| B> = (2L/Zf) int_U^inf B e^{-E} dE = (2L/Zf) int_U^inf b e^{-E} dE = (2/Zf) int_U^inf (L/J) b J e^{-E} dE = <v^2 F' b>.                 (I)

The first and the last equality are (M). The middle one exchanges the order of integration, which is allowed because int_U^inf |b| e^{-E} dE <= (int b^2 J e^{-E} dE)^(1/2) (int e^{-E}/J dE)^(1/2) and J(E) >= J(U) > 0, V not being constant.
Test function: f = sigma B is continuous, vanishes for E <= U and depends only on E and the direction. So A f = 0 and a f = |v| b 1_{E>U}, with |a f|^2 = (2/Zf) int_U^inf b^2 J e^{-E} dE finite and |f| <= |a f| (f is odd in v); so f lies in the function space of note 015.
Test the odd equation N o - A e/g = v with f: the term <f, A e> = -<A f, e> is zero, and (I) gives <|v| b 1_{E>U}, a o> = <sigma B, v> = <|v| B> = <v^2 F' b> = <|v| b, |v| F'>.
Since a(sigma F) = |v| F' 1_{E>U}, it follows that q is orthogonal to b(E)|v| 1_{E>U} for every such b. In words: averaged uniformly in POSITION over a running orbit, |v| has the mean J/L, and J/L times F' is 1.
(The average uniform in time is L/T; it would give L^2/(J T), which is below 1 for a nonconstant V, and is not what is used.)
Take b = F', which is allowed since int F'^2 J e^{-E} dE = L^2 int e^{-E}/J dE: then B = F, and (I) gives |a(sigma F)|^2 = <v^2 F'^2> = <|v| F> = Lam, while the orthogonality gives <a(sigma F), q> = 0.
Also <1,q> = <v,r> = gD - <v, sigma F> = eta. Hence |a o|^2 = |a(sigma F)|^2 + |q|^2 = Lam + |q|^2 and, with gD = |a o|^2 + |a e|^2 from Step 2,

    |q|^2 + |a e|^2 = eta,   0 <= eta(g) <= eta(g0) for g <= g0,   |r| <= |q| (r is odd in v).                        (2)

**4. The term linear in r.** W0 is continuous on the graph and W0' = W0 - w0, so a* W0 = v W0 - v W0' = v w0. Thus <w0 v, r> = <W0, q> = <W0 - (L W0/J)|v| 1_{E>U}, q>, whose first factor has norm dW. (By (M), b = L W0/J makes b |v| 1_{E>U} the projection of W0 1_{E>U} on the functions of that form, and what is left has the squared norm
(2/Zf) int_U^inf W0^2 (T - L^2/J) e^{-E} dE, the first term of dW^2; the trapped part of W0 is not touched and gives the second term. This b is allowed in Step 3, since
int b^2 J e^{-E} dE = L^2 int W0^2/J e^{-E} dE <= int W0^2 T e^{-E} dE, which is finite because W0 is in L2(mu); here L^2 <= J T by Cauchy and Schwarz.) So |<w0 v, r>| <= dW |q|.
Insert w = w0, <w0> = 0, o = sigma F + r, g D = Lam + eta in (1), with s = |q|:

    g^3 l4 >= Lam4 - eta|F|^2 - 2(dW + gD |F|) s - gD s^2 - <v e, N^-1 v e>.                                      (3)

**5. The even part.** Write e = sum e_n(x) h_n(v), n even, h_n the normalised Hermite polynomials, z_n = sqrt(n) e_n, y = |a e|^2 = sum_{n>=2} |z_n|^2; norms and averages of functions of x alone are those of e^{-V} dx/Z. The Hermite levels of v e give <v e, N^-1 v e> = |u|^2 + sum_{n=3,5,..} |z_{n-1}/sqrt(n-1) + z_{n+1}/sqrt(n)|^2, u = e_0 + z_2.
By (p+q)^2 <= 2p^2 + 2q^2 the sum is at most |z_2|^2 + (7/6) sum_{n>=4} |z_n|^2.
Level 0 of N e = A o/g says that e^{-V} o_1 is constant, and <o_1> = gD, so o_1 = gD Z e^V/L. Level 1 of the odd equation gives u' = g h + V' z_2, h = gD Z e^V/L - 1.
Since e has mean zero, <u> = <z_2>. A periodic function stays within (1/4) int |u'| dx (over one period) of the middle of its range. int |h| dx <= 2L, because gD <= L^2/(Z J0) (known upper bound, Hairer and Pavliotis; note 009;
it also follows in one line from Step 2 and the formula for o_1: gD >= |a o|^2 >= |o_1|^2 = (gD)^2 Z J0/L^2).
int |V' z_2| dx <= (int V'^2 e^V)^(1/2) (Z)^(1/2) |z_2| = 4 kap |z_2|. So |u|^2 <= |z_2|^2 + (kap |z_2| + g L/2)^2 <= (1 + 2 kap^2)|z_2|^2 + g^2 L^2/2.
Altogether <v e, N^-1 v e> <= (2 + 2 kap^2) y + g^2 L^2/2.

**6. Sum.** gD <= L^2/(Z J0) <= 1 and s^2 + y = eta, s <= sqrt(eta). (3) gives g^3 l4 >= Q0 - alpha eta - 2 beta sqrt(eta), which is positive when eta < eta*. By (2) eta(g) <= eta(g0) < eta* for all g <= g0. Existence: g D(g) -> Lam as g -> 0. QED

## Size of the threshold
The criterion is crude. For V = A cos x, eta* in the limit g0 -> 0 is 0.0251, 0.0082, 0.0018, 0.0003 for A = 0.5, 1, 1.5, 2 (floating point), so g0 is of order 0.001 at A = 1, while the sign is in fact positive at every friction (Theorems 1 and 2 of the README).
For three potentials without symmetry (two of them with two wells, one with three, saddles at different heights) the referee found g0 of about 0.0014, between 0.0003 and 0.001, and at least 0.0003. All these numbers are floating point, not certified.
The certificates of `low/` and `low/family/` are far sharper, but have to be computed for each potential. That such a certificate exists for every V at some friction is Theorem H in `low/family/REPORT.md`.
