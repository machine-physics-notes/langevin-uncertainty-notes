# From one potential to a range: V = A cos x, all A in a cell at once (main session, Claude Opus 5.6, 2026-12-24)
In units m = T = 1, period 2 pi, A is (half the barrier)/kT, so "every A in a range, every g" means every temperature in a range, every friction, for the cosine potential.

**Middle, family.py.** As MIDDLE.md with sin x -> A sin x, moments <cos jx> = (-1)^j I_j(A)/I0(A), 1/K <= e^{2A}, ||w''||^2 <= (1 + A/K)||rho||^2. A = Ac + al u, g = gc + h t, |t|, |u| <= 1:
trial functions are polynomials in t (degree J) and u (degree JA) with -L_c P_ij = delta v + h S P_{i-1,j} + al B P_{i,j-1}, B = sin x d_v; residual coefficients again finite sums.
The constant in r2 = v p1 - d + L p2 is any number: subtracting the mu_A-mean afterwards (that is what the exact problem needs, <L p2>_A = 0) only lowers the norm. d_ij is defined as the
(0,0) coefficient. Measure: mu_A/mu_Ac = r, |r - 1| <= e^{2 al} - 1, |r - 1 - u r'(0)| <= 2 al^2 e^{2 al}, r'(0) = -al (cos x - <cos x>). The functional
lh = <R p2, v p1>_A - <p2>_A <v p1>_A + <v p1>_A <R p1, p1>_A is expanded to first order in u exactly (l4 + u lu1, both polynomials in t) and the rest is bounded by norms (rem, var).
Lower bound = min over t of min(l4 + lu1, l4 - lu1) - var - err, with err the same expression as in MIDDLE.md M2.

**High end, high_family.py (first version, superseded by asym.py below; not needed and not included in the public folder).** Trials p1 = chi + (q/g) h_1, p2 = eta + (z/g) h_1 of HIGH.md at the centre Ac. For A = Ac + u the only new residuals are at level 0: u sin x q/g in r1 (mean zero under mu_A) and
u sin x z/g minus a constant in r2. They enter Lemma H as h-parts. Norms change by at most e^{|u|}, means by at most (e^{2|u|} - 1)<|f|>. Every error term times g is non-increasing in g: one evaluation per cell.
Result: A in [0.1, 2], g >= 1500 and A in [2, 3], g >= 10000 (margins printed by the script).

**High end by one cell, asym.py** (replaces the high_family.py cells). Write s = 1/g, f = sum_n s^n F_n(x) h_n(v) for p1 and p2. Row n >= 1 of -L p1 = v, multiplied by s^(1-n), and row 0 divided by s:
  n F_n - sqrt(n) F_{n-1}' - s^2 sqrt(n+1) (d_x + A sin x) F_{n+1} = delta_{n1},     -(d_x + A sin x) F_1 = 0,
a problem that depends on sig = s^2 only and is regular at sig = 0 (the overdamped limit). For p2 the right sides are sqrt(n) F1_{n-1} + sig sqrt(n+1) F1_{n+1} (n >= 1) and F1_1 - const (n = 0), F1 the levels of p1.
One polynomial in sig (degree J) and u (degree JA) serves all sig in [0, 1/G0^2], that is all g >= G0 up to infinity. If rho_n are the scaled residuals, the true residual is s^(n-1) rho_n (n >= 1), s rho_0 (n = 0):
the part n >= 1 is d_v* w with ||w||^2 = sum_n ||s^(n-1) rho_n||^2/n, the part n = 0 is an h-part. Lemma H with Gam/g and hb = kap + c1/g, both largest at g = G0, gives
  g ||d_v e1|| <= a1 = W1 + sqrt(Gam/g) R01,  ||Pi e1|| <= b1 = hb W1 + (Gam/g) R01;  a2 = W2 + b1 + sqrt(Gam/g) H, b2 = hb (W2 + b1) + (Gam/g) H, H = R02 + 3 a1.
g l4 is s-even: g<R p2, v p1> = <F2_0 F1_1> + sum_{n>=1} (-1)^n [sig^(n-1) sqrt(n) <F2_n F1_{n-1}> + sig^n sqrt(n+1) <F2_n F1_{n+1}>], g D = <F1_1>, <R p1, p1> = sum (-1)^n sig^n <F1_n^2>.
Error of g l4: b2 ||F1_1|| + a2 ||(1-Pi) v p1|| + ||F2_0|| a1 + ||F2_1|| b1 + (1/g) ||(1-Pi) v (1-Pi) p2/s|| a1 + a2 b1 + 3 a1 (b2 + a2/g) + a1 (||p1|| + E1)^2 + ||F1_1||(2||p1||E1 + E1^2), E1 = a1/g + b1.
Checks: at sig = 0 it returns the overdamped value 0.890775 (HIGH.md: 0.8907754618); at g = 5 and 10 it returns 0.899869 and 0.893016 against 5 x 0.179974 and 10 x 0.0893016 from middle.py.
