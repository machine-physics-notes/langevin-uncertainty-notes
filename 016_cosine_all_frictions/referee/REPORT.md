# Referee report 016. Model: Claude Opus 5.6 (claude-opus-5-6), fresh reader, 2026-12-24. AI-generated, not a human review.
## Verdict per claim
| claim | verdict |
|---|---|
| C1 l4 > 0, g >= 50 | HOLDS (margin 0.167 in g l4; code is plain floating point, no enclosure) |
| C2 l4 > 0 on [0.0021, 1500] | HOLDS on [0.00321, 1500] by the recorded cells; the strip [0.0021, 0.00321] rests on one text line (deep_1.txt), not rerun here. C3 covers that strip |
| C3 g^3 l4 >= 0.0128, g <= 0.1 | HOLDS; every step re-derived; two repairable text defects |
| C4 g D nondecreasing, d(gD)/dg = 2 g abs(d_v e1)^2 | HOLDS for every smooth periodic V (e1 = the even-in-velocity part of the UNSCALED phi1) |
| C5 | **FALSE (taken to be the planted one)**. l4/D is decreasing, not nondecreasing, on (0,1]: 466.57 at g = 0.05, 119.94 at 0.1, 2.509 at 1; it behaves like 1.09/g^2 as g -> 0. First half (g^3 l4 nondecreasing): no violation on 90 points in [0.04, 300], but no proof is offered anywhere |
| C6 | HOLDS given C1-C3 (union (0,0.1], [0.0032,1500], [50,inf), no gap); does not use C5. 8.96 matches the text of 010 Theorem E (010 itself was not re-refereed) |

## Step by step
**C3.** Step 1 OK (elimination of o2, test by w(E), rescaling w/g^2). w Lipschitz across E = 1 is enough, because w is continuous and so A w = 0 weakly.
Step 2 OK (class independent of g; P = o attains the maximum). The text should say that P and f lie in the hypoelliptic space.
Step 3 OK (sigma F and sigma H vanish at E = 1, so the jump of sigma on E < 1 is harmless).
Step 4 OK (a*W = v w on both sides, W and W' continuous; b_k(1) = 0 is needed and true).
Step 5 OK with a GAP in one sentence. "u_2 = 0 at both ends" gives only u_2^2 = O(1-|Y|), which is NOT o((1-|Y|)^{3/2}). One needs u_2' = -sin(x) z' with z' bounded, so u_2 = O(x^2) and u_2^2 = O((1-|Y|)^2). True, one line.
The identity -(p f')'/(p f) = 3/(1-Y^2) + 6/25 was checked by hand. Row constants 1.1727, 1.1776, 1.1583 <= 1.18 checked.
WRONG number, harmless: "numerical best constant 3.99". A Ritz upper bound gives <= 3.8018 (lemma.py). The proof uses 3.24.
Step 6 OK. Step 7 OK (sign of <Re,r>, N^-1 weight, level 0 exactly zero).

**C2.** M1, M2, M3 OK: Bochner with V'' >= -1, 1/K <= e^2, worst g of the cell on the correct side each time, all error terms present. The code bounds what the text says:
the variable `c1` in the code is c1^2; the residual lives in the (K+2, N+2) space, where L is exact; the error of D_j enters r2; the Bessel index range suffices; Gram matrices are right for cos and sin levels; the polynomial minimum is valid.
Rounding assumes the standard model for BLAS and scipy sums.

**C1.** Residual cancellation, Lemma H, all error terms and the monotonicity in g OK.

## Independent numbers
fe.py: finite elements in velocity, Fourier in x, l4 as <v phi3> (a different formula from theirs).
| g | g D | g^3 l4 |
|---|---|---|
| 0.0125 | 0.158400 | 0.178707 |
| 0.05 | 0.191364889 | 0.223212775 |
| 0.1 | 0.221411820 | 0.265551462 |
| 1 | 0.482665523 | 1.211241259 |
| 10 | 0.621107961 | 89.301646 |
| 60 | 0.623783029 | 3207.0148 |

The values at 0.05 and 0.1 lie inside the Arb brackets of certD.py. Eight C2 cells rerun (neg.py): published minlo reproduced, never above the FE value at the ends and centre.
chain.py, own quadrature in (x, velocity): Lam 0.128850, F2 0.049391, wF 0.091020, <w> -0.253840, en 0.105700, d1 0.167047, d2 0.136244.
Own value of bound (3): 0.01431 / 0.04759 / 0.07803 at g0 = 0.1 / 0.05 / 0.0125 (certified 0.01280 / 0.04621 / 0.07677, lower as it must be).
The identities of Step 3 hold to 8e-5 or better (interpolation level), and the inequalities of Steps 1, 4, 5 hold, with the true phi at g = 0.1, 0.05, 0.02. Bound (1) with 200 w per g (the report's w plus 199 random ones) never exceeds the truth.
C4 for an asymmetric three-harmonic V: finite difference and formula agree to about 1.5e-8 absolute at g = 0.3, 1, 4 (c45.py).

## Negative controls (neg.py, neglow.py)
Rejected: sin x sign flipped, friction sign flipped, V = 0 at g = 0.1, 1, 10, 60 (minlo = -err), too coarse grids. low2 at g0 = 0.15 fed g D = 0.2440 (the true value is 0.2462) gives -0.019; with the sign of <w> flipped -0.21.
NOT rejected: sin x coefficient 1.01 with unchanged measure (R2 rises from 1e-12 to 4e-3, bound still positive). A small operator error is therefore not caught by the certificate itself; the agreement with fe.py is what excludes it.

## Gaps, by severity
1. C5 must be dropped (second half false, first half unproved).
2. C2 bottom strip [0.0021, 0.00321]: one line of output, no command recorded, a 231 s run, not repeated here. union.py ignores it. Record it properly or claim [0.0033, 1500].
   The cell [0.00321, 0.00524] did not finish within the two-minute limit in three attempts; [0.00524, 0.00854] was reproduced exactly. All below 0.1, so C3 covers them.
3. low2 Step 5: the boundary-term sentence (above).
4. low2: 3.99 should be about 3.80.
5. certD.py as saved does not run g0 = 1/80. bound(1,80,64,1000) was run here: g D <= 0.158402851, confirmed.
6. high.py has no interval arithmetic; harmless with this margin, but "certified" needs that caveat.
7. Regularity and integration by parts for phi1, phi2 are imported from 015 and were not re-refereed here.
