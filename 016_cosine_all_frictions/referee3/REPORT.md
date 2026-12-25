# Referee 3 report, 016 general theorem. Model: Claude Opus 5.6 (claude-opus-5-6), fresh context. 2026-12-24. AI-generated, not a human review.
Disclosure: the brief did not exist yet when I started. While looking for it I read ../referee/REPORT.md and ../referee2/REPORT.md (claims for the cosine), before I could read the rule not to. Neither treats Theorem G,
except that referee 1 passes Step 2 for every potential. The verdicts below are from my own derivation and my own code (sol.py, red.py, chk.py, e2e.py, e4e5.py, last.py, e3dig.py).

## Verdicts
- E1 HOLDS. E2 HOLDS (existence only, no rate). E3 HOLDS. E4 HOLDS. **E5 is the planted claim: it does not follow from anything here** (not refuted by an example: that would need l4 <= 0 somewhere).

## E5
Theorem G uses g0 D(g0) only through eta(g0) = g0 D(g0) - Lam, because eta is monotone in g (Step 2). The number g0^3 l4(g0) > 0 bounds neither eta(g0) nor l4 at smaller g. Nothing monotone replaces it: g^3 l4 is NOT monotone in g.
V = 0.128 cos x - 0.05 sin x: g^3 l4 = 0.3796 (g -> 0), 0.3455 (0.01), 0.2969 (0.03), 0.2382 (0.06), 0.1252 (0.2), 0.0876 (0.4), 0.0789 (0.7), then it rises (own solver, l4 by two formulas, equal to 7 digits).
Also, positivity at large g is known for every V (010, Theorem E). So E5 without the Q0 condition would prove l4 > 0 at every friction for every V, which the project itself lists as open.

## Steps, derived again for general V (any number of wells, not even)
- Step 1 OK. w(E) must be continuous on the graph with |v w'| finite; then A w = 0 weakly and <w,A o2> = 0. GAP in the text only: l4 = <R phi2,-L phi2> + D<R phi1,phi1> needs <v phi2> = 0. CLAIM.md gets <phi1> = 0 from the parity of V;
  for general V normalise <phi1> = 0, and <v phi2> = -<R phi1, v phi1> = 0 by time reversal (the integrand is odd in v). One line is missing.
- Step 2 OK. Step 3 OK: sigma F and sigma H vanish at E = max V; the lower saddles are not touched.
- Step 4 OK. At fixed x, raising |v| moves a point along one path of the graph, from its well through the junctions to the running branch. W0 is an integral along that path, so it is continuous in v, a*W0 = v W0 - d_v W0 = v w0 has no delta terms,
  and wells that meet at a junction share the value there. The path is the same for v and -v.
- Reduced equation OK: flux on a trapped edge = Lam x (unnormalised weight enclosed), additive at junctions. w0 gives exactly Lam4: Dirichlet form - Lam|F|^2 = formula of 008 Theorem 1, 8 digits, on 6 potentials (1, 2 and 3 wells).
- Even part (E3) OK: <u> = <z_2>; u' = g h + V' z_2; |u - mid| <= (1/4) int|u'|; int|h| <= 2L; int|V' z_2| <= 4 kap|z_2|. Rows n >= 3: z_4 gets 7/6, z_6 gets 11/15, later rows less. OK.
- gD <= 1 OK (g D <= L^2/(Z J0) <= 1). Final sum and the root eta* OK. E2 needs Lam4 > 0, which is 008 Theorem 1 and strict for V not constant, and g D -> Lam.
- E4 OK: the constant k drops out because u and K are odd; the free constant in P is legitimate because int u' = 0.

## Numbers (own solver: collocation in x, Hermite in velocity, block elimination; reproduces g D = 0.482665523, g^3 l4 = 1.211241259 for cos x, g = 1)
A2: V = .35cos x+.55sin x+.75cos2x-.3sin2x, wells -1.422 and -0.212, saddles 0.630 and 1.100. B2: .12,.2,.3,-.1, wells -0.535 and -0.103, saddles 0.250 and 0.420. "three": three wells, saddles 0.483, 0.695, 0.840. None is even.
Lam / Lam4 / |F| / dW / kap^2 / eta*(0): A2 .106607/.117788/.1968/.3050/5.245/.004206; B2 .351814/.320661/.4259/.3130/.5743/.025469; three .168340/.181490/.2617/.3234/5.953/.006327.
With the true phi1, phi2 (A2 at g = .1, .03, .01; B2 at .1, .03; three at .05; cos at .1): |q|^2+|ae|^2 = eta and <1,q> = eta to 5e-6 or better, <w0 v,r> = <W0,q> to 6 decimals, flux lemma to 1e-12, every inequality on the right side.
Chain, A2 at g = .01: true .148285 >= o2 dropped .147865 >= (1) with w0 .145360 >= final bound -.306. Nearly all of the loss is in the last estimates, none is at the separatrices.
Theorem G end to end:
| V | g | eta | eta* | true g^3 l4 | bound |
|---|---|---|---|---|---|
| B2 | .002 | .029991 | .025459 | .341478 | hypothesis fails |
| B2 | .0014 | .025206 | .025464 | .338284 | .0021 |
| B2 | .001 | .021371 | .025466 | .335689 | .0334 |
| A2 | .001 | .006516 | .004205 | .126731 | hypothesis fails |
| A2 | .0003 | .003056 | .004206 | .121967 | .0240 |
| A2 | .0002 | .002085 | .004206 | .120646 | .0458 |
| three | .0003 | .002210 | .006327 | .184215 | .0956 |
So g0 is about .0014 (B2) and between .0003 and .001 (A2). These rows are floating point, not certified; g D at g = .0003 changes by 1.2e-4 between 141 and 181 points in x.
E3 fuzz (random V, up to 5 harmonics, g = .1 to 10): one run gave |u|^2/bound = 1.32. It is a FALSE ALARM from my grid: at 61 points u has a Fourier tail of order 1; at 101 and 181 points the ratio is .0124 and .0125.
The largest ratio among the six worst cases, once resolved, is .164. The remaining cases of the fuzz were run at 61 points only.
E4: A = .5, 1, 2 at g = .05 to 5, 121 choices of the constant each: cost1 <= bound always; the formula for O_1 holds to 7e-7 or better.

## Gaps, by severity (none breaks E1 to E4)
1. E5 must not be stated.
2. The head of family/REPORT.md says "an explicit eta*(V) > 0" such that g0 D(g0) - Lam <= eta* is enough. But eta* depends on g0 through Q0, and Q0 > 0, that is g0^2 < 2 Lam4/L^2, is a separate hypothesis. Theorem G itself has it right.
3. The <v phi2> = 0 line (Step 1) is missing for V that is not even.
4. M_b must be called the UNNORMALISED weight int e^-E dx dv (008 says "equilibrium weight"); with a normalised one w0 and Lam4 are wrong.
5. "Such a g0 exists for every V" must say nonconstant (Lam4 = 0 for constant V).
6. The criterion is sound but weak: g0 of order 1e-3 to 1e-4. Say so where the theorem is quoted, and say that eta* and g D are not certified numbers.

## Corrected wording
"Let V be smooth, periodic with period L, not constant, with finitely many critical points. Let g0 > 0 satisfy g0^2 < 2 Lam4/L^2 and g0 D(g0) - Lam < eta*(V, g0), with eta* as displayed. Then l4(g) > 0 for all 0 < g <= g0. Every sufficiently small
g0 > 0 satisfies both conditions (no rate is given). Positivity of l4 at one friction is not enough."
