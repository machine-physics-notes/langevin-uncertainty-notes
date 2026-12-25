# Derivation behind middle.py (main session, Claude Opus 5.6, 2026-12-24)
Notation: L the generator, L* its adjoint, <.> and ||.|| in L2 of the equilibrium law, Pi the average over v, R the reversal of v, A = v d_x + sin x d_v, K the spectral gap in x, D and l4 as in the README. h_n = normalised Hermite functions, f = sum_n f_n(x) h_n(v), v h_n = sqrt(n+1) h_{n+1} + sqrt(n) h_{n-1}, d_v h_n = sqrt(n) h_{n-1}. Hence
(L f)_n = sqrt(n) f_{n-1}' + sqrt(n+1) (f_{n+1}' + sin x f_{n+1}) - g n f_n. L commutes with P: (x,v) -> (-x,-v). phi1 is odd under P (even levels are
sine series, odd levels cosine series), phi2 is even under P (even levels cosine, odd levels sine). So <phi1> = 0 automatically.

**M1. Resolvent bound.** Let -L f = h, <f> = <h> = 0, a = ||(1-Pi) f||, b = ||rho||, rho = Pi f. Solve -(w'' - V' w') = rho on the circle (<rho> = 0).
||w'||^2 = <rho, w> <= ||rho|| ||w||, ||w||^2 <= ||w'||^2/K, so ||w'|| <= b/sqrt(K). Integration by parts: b^2 = ||w''||^2 + <V'' w', w'>, V'' = -cos x >= -1, so
||w''||^2 <= b^2 (1 + 1/K). L*(v w') = -A(v w') - g v w' ; A(v w') = v^2 w'' - V' w' = (w'' - V' w') + (v^2 - 1) w'' = -rho + (v^2-1) w''.
<h, v w'> = <-L f, v w'> = <f, -L*(v w')> = <f, -rho + (v^2-1) w'' + g v w'> = -b^2 + <(1-Pi) f, (v^2-1) w'' + g v w'>.
||(v^2-1) w'' + g v w'||^2 = 2||w''||^2 + g^2 ||w'||^2 <= c1^2 b^2, c1^2 = 2(1 + 1/K) + g^2/K. So b <= c1 a + ||h||/sqrt(K).
Also g ||d_v f||^2 = <h, f> <= ||h|| ||f|| and a <= ||d_v f|| (Gaussian Poincare). With ||h|| = 1, y = sqrt||f||:
y^2 <= sqrt(a^2 + (c1 a + c2)^2) <= sqrt(1 + c1^2) a + c2 <= sqrt((1 + c1^2)/g) y + c2, c2 = K^(-1/2). So ||f|| <= Gam ||h||, Gam = ((s + sqrt(s^2 + 4 c2))/2)^2, s^2 = (1+c1^2)/g.
K >= e^{-2}: the flat measure on the circle has gap 1, the density exp(-cos x) has max/min = e^2 (Holley-Stroock). Gam decreases in g through s except for c1^2: the code
uses the largest c1 and the smallest g of the cell.

**M2. From residuals to l4.** p1, p2 trial functions, <p1> = 0. r1 = v + L p1, e1 = phi1 - p1 = G r1: ||e1|| <= E1 = Gam ||r1||,
||d_v e1||^2 = <r1, e1>/g <= ||r1|| E1/g, ||v e1|| <= ||d_v e1|| + ||d_v* e1|| <= 2 ||d_v e1|| + ||e1||  (||d_v* f||^2 = ||d_v f||^2 + ||f||^2).
D = <v phi1>, Dh = <v p1>, |D - Dh| = |<v, e1>| <= ||e1||. r2 = v p1 - Dh + L p2 (mean zero exactly), m2 = <p2>, e2 = phi2 - (p2 - m2):
-L e2 = r2 + v e1 - <v e1>, so ||e2|| <= Gam (||r2|| + ||v e1||).
l4 = <R phi2, -L phi2> + D <R phi1, phi1> = <R phi2, v phi1> + D <R phi1, phi1> (because <phi2> = 0).
[Derivation: l4 = <v phi3> = <-L* psi1, phi3> with psi1 = -R phi1 (since -L* R phi1 = R(-L phi1) = R v = -v) = <psi1, v phi2 - D phi1>
 = <v psi1, phi2> - D <psi1, phi1>; v psi1 = -v R phi1 = R(v phi1); so = <R(v phi1), phi2> + D <R phi1, phi1>.]
Estimate lh = <R p2, v p1> - m2 Dh + Dh <R p1, p1>;  |l4 - lh| <= ||p2|| ||v e1|| + ||e2|| (||v p1|| + ||v e1||) + |D - Dh| (||p1|| + E1)^2 + |Dh| (2||p1|| E1 + E1^2).
(||p2 - m2|| <= ||p2||.)

**M3. A whole cell of frictions at once.** g = gc + h t, |t| <= 1, h = rho gc, p1 = sum_j t^j P1_j, p2 likewise, with -L_c P1_j = delta_{j0} v + h S P1_{j-1},
-L_c P2_j = v P1_j - D_j + h S P2_{j-1}, L_c the operator at gc, solved approximately by one sparse factorisation. The residuals are polynomials in t with coefficient functions
that are FINITE Fourier x Hermite sums; they are evaluated on a basis two modes and two levels larger, where L maps exactly. sup_t ||r|| <= sum_j ||R_j||.
lh(t) is a polynomial of degree 3J; its minimum over [-1,1] is bounded below on 4000 pieces (value - half width x |derivative| - second derivative bound).
Norms: ||f||^2 <= (e/I0(1)) sum of squared coefficients. Inner products: exact Bessel moments <cos jx> = (-1)^j I_j(1)/I0(1) (Arb).
Rounding: every sum gets an a priori bound gamma_k * sum |terms|. The solver itself needs no error control: only its residual enters.
