# L1 family report: V = A cos x, low-friction end for every A in [0.1, 3]
AI-generated (Claude Opus 5.6), 2026-12-24. Not peer reviewed. Read by a referee session of the same model (`referee4/REPORT.md`): F1 to F5 and `vcell.py` confirmed, two repairs asked for and written in below (marked R4). The main session also checked F1 to F4 and the constant shift by hand. Sharper version of ../REPORT.md (which stays as it is); same notation.

## Result
**g^3 l4(g) > 0 for all 0 < g <= g1 and EVERY A in the range (PROVED, computer-assisted, Arb; cells in A with no gap, `out_verify_all.txt`):**

| range of A | g1 | cells | smallest certified lower bound of g^3 l4 |
|---|---|---|---|
| [0.1, 3] | 0.05 | 192 | 0.00073 (near A = 0.102) |
| [0.2, 0.5] | 0.1 | 66 | 0.0027 |
| [0.5, 2] | 0.2 | 56 | 0.0019 (near A = 1.73) |
| [2, 3] | 0.1 | 38 | 0.00010 (near A = 2.97) |

The bounds are lower bounds with margins chosen by the cell search, not estimates of l4. The middle interval therefore has to start at 0.05 for A in [0.1, 0.2], 0.1 for [0.2, 0.5], 0.2 for [0.5, 2], 0.1 for [2, 3] (or 0.05 everywhere).
The floats 0.1 and 0.2 are a hair above 1/10 and 1/5; `edge.py` certifies two small cells that contain the exact numbers. A tampered certificate fails.
General potential: Theorem G (a finite certificate at g1 proves l4 > 0 on (0, g1]) and Theorem H (such a certificate exists for every nonconstant V, at small enough g1), below.

## Proof, for V = A cos x (what changes against ../REPORT.md)
T = S - 𝒜/g with 𝒜 = v d_x + A sin x d_v; S = D*D; w = e^{-A cos x}/(2 pi I0), I0 = I_0(A); Phi_j, Lam2 = g D, Lam4 = g^3 l4 as before; Phi1 = e1 + o1. Step 1, Lemma A and Lemma B hold word for word for every V.

**F1 (choice of e; replaces Step 2, constant 1 instead of 1.7).** e = chi(E) - g R1(x), chi = a1 E + a2 E^2, R1' = sigma2 := Pi(v^2 e1) (odd in x, so its integral over the circle is 0), int R1 dx = 0. Then
h_o + 𝒜e/g = v e1 - v sigma2 =: k, and k has no h_1 component. With b_n = sqrt(n) (e1)_n (n even >= 2):
  |k|_*^2 = int sum_{m=3,5,..} (b_{m-1}/sqrt(m-1) + b_{m+1}/sqrt(m))^2 dw <= sum b_n^2 = |D e1|^2.
[(y+z)^2 <= (1+th)y^2 + (1+1/th)z^2 with th_m = 1/(m-2): the coefficient of b_n^2 is (n-2)/(n-1) + 1/(n-1) = 1 for n >= 4, and 1 for n = 2.]
R1 term: S e1 = 𝒜 o1/g tested with functions of x gives Pi(v o1) = Lam2 I0 e^{A cos x}. Let W = 2 sum_{k>=1} (-1)^k I_k(A)/(I0 k^2) cos kx, om = I0 e^{A cos x}(W + ch), ch >= 0. Testing S o1 = v + 𝒜e1/g with v om:
  -2g<h_e,R1> = 2 g Lam2 <R1>_w,   <R1>_w = g G0 + A <De1, v sin x om>,   G0 = ch(1 - Lam2 I0^2) + 2 Lam2 sum (-1)^{k+1} I_k(A)^2/k^2 >= 0 as Lam2 I0^2 <= 1.
So this term is >= -beta2 |De1|^2 - (g Lbar nu)^2/beta2 with nu = A |sin x om|_w.

**F2 (energy function).** q(E) = sqrt(2(E - bA)), q0 = q(A), b = 0.19; p = c sign(v) (q - q0) for E > A, 0 below. (With b near 1 - 8/pi^2 the slope is right both at the separatrix and at large E; <v,p> agrees with the optimum to about 1e-4 at the values of A tried.)
N_ij = <DH_i, DH_j> for H_1 = p, H_2 = sign(v)(q^3 - q0^3); l = 2<v,p> - N_11; delta = o1 - p; X^2 = |D delta|^2 + |De1|^2. As before Lam2 = l + X^2, <delta,v> = X^2 + l - <v,p>.
Also <D delta, DH_i> = <v,H_i> - N_1i =: eps_i (because <Do1,DH> = <S o1,H> = <v,H> for 𝒜H = 0).

**F3 (the h_1 component is known exactly).** For ANY odd-in-v energy function p, e^{-A cos x} Pi(v p) is constant (same argument as for o1). So Pi(v o1) = Lam2 I0 e^{A cos x}, Pi(v p) = <v,p> I0 e^{A cos x}, and with o1', p', delta' the parts without h_1:
  |o1|^2 = Lam2^2 I0^2 + |p' + delta'|^2,   |p'|^2 = |p|^2 - <v,p>^2 I0^2,   |delta'|^2 <= |D delta'|^2/3 <= |D delta|^2/3.
Let P3 = (ga0 + ga1 cos x) He3(v) + ga2 He5(v) and rho = p' - P3. For Lam2 in [l, Lbar], th = Ls - l, xi = Lbar - l, any number Ls:
  2 Lam2 <delta',P3> <= 2 Ls <delta,P3> + c3,  c3 = 2|P3|_* max( (2/3) th (th/3)^{1/2}, |xi - th| xi^{1/2} )   [|<delta,P3>| <= X |P3|_*, and max of |X^2 - th| X on 0 <= X^2 <= xi],
  2<delta',rho> <= beta |delta'|^2 + |rho|^2/beta,   Lam2^3 <= l^3 + X^2 (Lbar^2 + Lbar l + l^2).

**F4 (sum).** Q = v chi - S0 v - Ls P3 with a constant S0, s = S0 - <chi>. H = eta1 H_1 + eta2 H_2. D*u = Q + 𝒜e~/g1. 2<delta,Q> = 2<D delta, u - DH> + 2 sum eta_i eps_i + 2t<De1,De~>. Completing squares, for ALL 0 < g <= g1:

  Lam4 >= 2<p, v(chi - <chi>)> - |D chi|^2 + 2 s eps_1 + 2 sum eta_i eps_i - c3 - l( l^2 I0^2 + |p'|^2 + |rho|^2/beta ) - (g1 Lbar nu)^2/beta2 - |u - DH|^2/c_o - |De~|^2/c_e,      (F)
  c_o = 2s - (Lbar^2 + Lbar l + l^2) I0^2 - |p'|^2 - |rho|^2/beta - Lbar(1+beta)/3 > 0,
  c_e = 2s - (Lbar^2 + Lbar l + l^2) I0^2 - |p'|^2 - |rho|^2/beta - 1 - beta2 > 0,
and Lbar >= |u1|^2 + |De~1|^2, D*u1 = v + 𝒜e~1/g1 (Lemma B). |u - DH|^2 = |u|^2 - 2<Q,H> + |DH|^2.

**F5 (a whole cell of A).** Certificate = exact binary floats, fixed in the cell. `vcell.py` evaluates (F) in Arb: value at the centre, plus (A - centre) times an enclosure of the derivative over the cell (dual numbers with ball entries); c_o, c_e > 0 and the
other side conditions are checked on the whole cell. Certificate sums: Taylor expansion of int cos kx e^{-A cos x} dx in A to order 5 with the remainder bound I0(A). Integrals with <v E^m, H_i>: erfc in closed form.
|p|^2, N_ij: with E = A(1+z), J(E) = sqrt(A) j(z), they are Laplace transforms in A of fixed nonnegative functions of z (|p|^2 after one integration by parts, T = J'); value and first derivative at the centre by `acb.integral` with the elliptic function,
second derivative bounded by its value at a smaller A (complete monotonicity). `verify_all.py` re-evaluates every stored cell and checks that the cells cover the range with no gap, by exact comparison of floats.

## Checks (NUMERICAL)
`check_family.py` tests each identity and inequality against the solver of note 008, for five cells between A = 0.104 and 2.23, at g = 0.05, 0.02 and 0.2 (`out_check_family.txt`): identities agree to about 7 digits, every inequality has the right sign. Examples of the chain
true Lam4 >= Lemma A >= (F) before the squares >= (F) at the cell centre: A = 0.104: 0.18720, 0.18673, 0.02964, 0.02413; A = 1.015: 0.21823, 0.20487, 0.17292, 0.12957; A = 2.226: 0.02230, 0.02000, 0.01712, 0.01107.
So Lemma A itself loses little; at small A the loss is in F3 and F4.
Float search beyond the certified ranges: (F) stays positive at (A, g1) = (3, 0.2), (2.5, 0.3), (2, 0.4), (1, 0.4), (0.5, 0.3), (0.3, 0.15), (0.15, 0.1), (0.08, 0.03), (0.05, 0.01); negative at (3, 0.3).

## General potential
**Theorem G (certificate).** Let V be smooth on the circle, nonconstant, with finitely many critical points (hypothesis of 015); U = max V; w = e^{-V}/int e^{-V}; Im = int e^{-V} dx/2pi. Data: energy functions chi (even in v; it may differ from well to well), p and H (odd in v, zero for E <= U), a finite
expansion P3 (odd in v, no h_1 part), finite expansions e~, e~1 (even in v), numbers s, beta > 0, beta2 > 0, Ls >= l >= 0, Lbar > l, ch >= 0, g1 > 0, with Lbar Im^2 <= 1 where the sign of G0 is used (R4). If the right side of (F) is positive, with c_o, c_e > 0, then l4(g) > 0 for all 0 < g <= g1.
Here A cos x -> V, A sin x -> -V', I0 -> Im, om = Im e^{V}(W + ch), W'' = -(2 pi w - 1), int W dx = 0; the term 2 g^2 Lam2 G0, G0 = int om (w - Lam2/2pi) dx, is dropped if it is >= 0 or kept with its lower bound. PROVED, by the proof above with one change:
- Symmetry. V even was used once, for int sigma2 dx = 0. In general replace Phi1 by Phi1 + const, which shifts sigma2 by the same constant, and choose the constant so that int sigma2 dx = 0. This is allowed:
  the expression <R Phi2,T Phi2> + Lam2<R Phi1,Phi1> does not change under Phi1 -> Phi1 + C, Phi2 -> Phi2 + C Phi1. [The change is C(<R Phi1, T Phi2> + <R Phi2, v>) + C^2(<R Phi1,v> + Lam2) = -2C<v,Phi2> + 0, and
  <v,Phi2> = -<R Phi1, v Phi1> = -<e1, v o1> + <o1, v e1> = 0.] Lemma A only uses the equations and holds for the shifted pair; Lam2|e1|^2 >= 0 is dropped anyway.
- F3 needs only 𝒜p = 0 with p odd: Pi(v p) = <v,p> Im e^{V}. Lemma B and F4 use no property of V.

**Theorem H (completeness).** For every such V there are g1 > 0 and data as in Theorem G for which (F) is positive. So the method never fails for structural reasons: at small enough friction a finite certificate exists. PROVED from 008 Theorem 1 and 015 Lemma 2, as follows.
Take p = p0 and chi = chi0, the solutions of the reduced problem (sources v and v p0 - <v,p0>); then eps_1 = 0, l = <v,p0> = |Dp0|^2 = Lam2(0+), and
2<p0, v(chi0 - <chi0>)> - |D chi0|^2 - l(l^2 Im^2 + |p0'|^2) = |D chi0|^2 - Lam2(0+)|p0|^2 = Lam4(0+) > 0 (008, Theorem 1, V nonconstant). It remains to make the other terms small.
 (i) beta = 1, beta2 = 1, P3 with |rho|^2 as small as wished (finite expansions are dense in L2). Fix s so large that c_o, c_e >= 1 for all Lbar <= 1.
 (ii) Lam2(g) -> l (015, Theorem A). By Lemma B the infimum of |u1|^2 + |De~1|^2 over finite e~1 is Lam2(g1): e~1 = e1 gives equality, and finite expansions are dense in Hhyp (smooth functions: Albritton et al. Prop. 2.2, as used in 015), in whose norm the expression is continuous.
     So Lbar -> l can be reached as g1 -> 0; with Ls = l, c3 = 2|P3|_* xi^{3/2} -> 0 (P3 is already fixed). The term with nu is O(g1^2).
 (iii) Q is odd in v, so the solution Psi of T Psi = Q converges to a reduced solution H that is odd and zero on trapped states, with |D Psi|^2 -> |DH|^2 = <Q,H> (015, Lemma 2). Take this H; then eps_H = <v,H> - <Dp0,DH> = 0. As in (ii) the infimum over e~ of
     |u|^2 + |De~|^2 is <Q,Psi>, so inf( |u - DH|^2 + |De~|^2 ) = <Q,Psi> - 2<Q,H> + |DH|^2 -> 0. As c_o, c_e >= 1, the two loss terms go to 0.
(F) is positive in the limit, hence for some g1 > 0 and finite e~, e~1; it is continuous in the finitely many numbers, so they may be rational.
 (iv) [R4] The energy functions chi, p, H are still exact solutions of the reduced problem. Continuous functions of the energy that are piecewise polynomial with rational coefficients on each edge of the energy graph (p and H zero for E <= U, only finitely many
     nonzero pieces) are dense in the space of admissible energy functions in the norm |f| + |Df|, and (F) is continuous in that norm, because |v chi|_* <= |chi| + |D chi|. So chi, p, H may be replaced by functions with finitely many rational parameters.
     Finite Fourier and Hermite sums are dense because smooth compactly supported functions are dense in Hhyp and each of them is a limit of such sums. QED
Remark. This gives a second proof of 015 Theorem B(ii) (sign of the fourth cumulant at small g), in which nothing about Phi2 or Phi3 is needed: only the convergence of T^{-1} on sources odd in v.

## Gaps
- Same function-space input as ../REPORT.md (015 Steps 0 and 3; Theorem H also uses 015 Lemma 2, Theorem A and the density statement quoted there).
- Trust in python-flint and in `vcell.py`, one implementation. The floating search code `fam.py` is separate and agrees at the cell centres to 6 digits; the solver comparison above tests (F) at points, not the interval step F5.
- Tail bounds stated in comments, not computed: Bessel series after 40 terms, integrals beyond A z = 80 (added ball 1e-15; estimate below 1e-19), Fourier terms of W beyond k = 24 (added 1e-20).
- Theorem H gives no number for g1. A in (0, 0.1) and A > 3 are not covered.

## Dead ends
- Linear chi with H = 0 (as in the A = 1 proof, with the better p): negative at A = 0.1, 0.2 and 3 at g1 = 0.05 (floating point). The change that mattered most at small A was H (a q^3 term), then F3.
- Interval arithmetic in A without the derivative form: the balls blow up through cancellations between Bessel numbers.
Files: vcell.py, verify_all.py (rigorous); fam.py, sweep.py (search and cover); s_*.jsonl, u_*.jsonl (cells with certificates); out_verify_all.txt; check_family.py, out_check_family.txt; edge.py, out_edge.txt; lemA.py, t1.py (exploration).
