# Agent L2: the low-friction end, V = cos x (AI-generated, Claude Opus 5.6, 2026-12-24; not peer reviewed; read by a referee session, `../referee/REPORT.md`)
## Result
**g0 = 1/10. PROVED (computer-assisted): g^3 l4(g) >= 0.0128 for all 0 < g <= 0.1; also >= 0.0462 for all 0 < g <= 0.05 and >= 0.0767 for all 0 < g <= 0.0125 (l4 itself, not 24 l4).**
No asymptotic matching. Only one number about the full dynamics is used, an upper bound of g D(g) at the single friction g0. (True g^3 l4: 0.2656 at g = 0.1, 0.2232 at 0.05, 0.1787 at 0.0125.)

## Proof
Notation: hats are multiples of g: phi^ = g phi1 = e + o (e even, o odd in v); a = d_v, a* = v - d_v, N = a* a; sigma = sign v on E > 1; L2(mu) norms; Zf = int e^-E dx dv.
(P) (Af,h) + (f,Ah) = 0 for f, h in the hypoelliptic space (015/PROOF.md, Tools); phi1, phi2 exist there for every g > 0 (015, Step 0). A f(E) = 0 for f continuous on the energy graph.
The equations -L phi1 = v, split by parity:  N o - A e/g = v,  N e = A o/g.   J(E) = int_0^{2pi}|v|dx, T = J' (E > 1); J_t, T_t = J_t' the closed orbit (E < 1).

**Step 1, l4 from below by any function of the energy.** psi = v phi1 - D = psi_e + psi_o, -L phi2 = psi, l4 = <R psi, phi2> + D(|e1|^2 - |o1|^2).
With phi2 = e2 + o2: psi_e = gN e2 - A o2, psi_o = gN o2 - A e2. Pairing with e2, o2 and (P): <R psi,phi2> = g|a e2|^2 + g|a o2|^2 - 2<psi_o,o2> >= g|a e2|^2 - <psi_o,N^-1 psi_o>/g.
For w = w(E), even, continuous on the graph: <w,psi_e> = g<a w,a e2> (as <w,A o2> = 0), so g|a e2|^2 >= 2<w,psi_e> - g|a w|^2. Rescale w -> w/g^2, psi_o = v e1:
  g^3 l4 >= 2<w, v o - gD> - |v w'|^2 - gD |o|^2 - [ <v e, N^-1 v e> - gD |e|^2 ].                                                        (1)
**Step 2, g D is nondecreasing in g.** Claim: gD = max over odd P for which AP = N f has a solution f (even) of 2<v,P> - |aP|^2 - |a f|^2/g^2.
Proof: <v,P> = <a o,a P> + <e,AP>/g = <a o,aP> + <a e,a f>/g, so 2<v,P> <= |a o|^2 + |a e|^2 + |aP|^2 + |a f|^2/g^2, and |a o|^2 + |a e|^2 = gD (energy identity). Equality at P = o, f = g e.
The admissible class does not depend on g and each expression is nondecreasing in g. QED  (Equivalent: d(gD)/dg = 2g|a e1|^2.)
**Step 3, exact splitting.** F(E) = int_1^E 2pi/J, Lam = <|v|F> = (8 pi^2/Zf) int_1^inf e^-E/J dE = lim gD. Write o = sigma F + r, q = a r. For b(E) on E > 1, H = int_1^E b:
testing -L phi1 = v with sigma H gives <|v|b, a o> = <sigma H,v> = <|v|b,|v|F'>. Hence <q, b(E)|v| 1_{E>1}> = 0 for every b; and <1,q> = <a*1,r> = <v,r>. Therefore, with eta := gD - Lam,
  |q|^2 + |a e|^2 = eta,   <1,q> = eta,   and by Step 2   0 <= eta(g) <= eta0 := g0 D(g0) - Lam  for all g <= g0.                               (2)
Put y = |a e|^2, s = |q|, s^2 = eta - y. |r| <= s because r is odd (N >= 1).
**Step 4, linear terms.** Let W(E) = e^E int_E^inf w e^-E'; then a*W = v w, so <wv,r> = <W,q> = <W - (2pi W/J)|v|1_{E>1}, q>, |<wv,r>| <= d1 s,
  d1^2 = (2/Zf) int_1^inf W^2 (T - 4pi^2/J) e^-E dE + (1/Zf) int_{-1}^1 W^2 T_t e^-E dE.
sigma F = a*( a_k + b_k(E)|v|1_{E>1} ) + rho with b_k(1) = 0, so <sigma F,r> <= a_k eta + d2 s, d2 = |rho|; rho = sigma[F + b_k - a_k|v| - v^2(b_k - b_k')] for E > 1, -a_k v for E < 1.
**Step 5, the even part.** e = sum e_n(x)He_n/sqrt(n!), z_n = sqrt(n) e_n, y = sum |z_n|^2 (n = 2,4,..). <ve,N^-1 ve> = |u|^2 + sum_{n=3,5,..}|z_{n-1}/sqrt(n-1) + z_{n+1}/sqrt(n)|^2, u = e_0 + sqrt2 e_2.
Level 1 of the equation and the flux lemma (first Hermite component of phi1 = c e^V, c = DZ/2pi) give u' = g h - sin(x) z_2, h = gD I0(1) e^{cos x} - 1. V even => e is odd in x, so u(0) = u(pi) = 0.
On (0,pi) with probability m(x) = e^{-cos x}/(pi I0): split z_2 into its part along sin/m, fixed by int sin z_2 = g int h, and the rest z'. Then u = g u_h + u_2, u_2' = -sin z', u_2 = 0 at both ends,
u_h = int_0^x (h - H sin^2 e^{cos}/(pi I1(1))), H = pi(gD I0^2 - 1).
Lemma: int m u_2^2 <= (1/3.24) int m (u_2'/sin)^2. Proof: put Y = -cos x, p = e^Y/sqrt(1-Y^2); test function f = (1-Y^2)^{3/2} e^{-3Y/5} > 0 has -(p f')'/(p f) = 3/(1-Y^2) + 6/25 >= 3.24; write u_2 = f k and
integrate by parts (boundary terms vanish since u_2^2 = o((1-|Y|)^{3/2})). (Numerical best constant 3.99.)
With (a+b)^2 <= (1+t)a^2 + (1+1/t)b^2, t = 0.4 for u, 0.61, 0.32, 1, 1, .. for rows n = 3, 5, 7, ..:   <ve,N^-1 ve> - gD|e|^2 <= 1.18 y + 3.5 g^2 |u_h|^2.
**Step 6, collect.** Insert in (1); C = 1.18, d = d1 + gD d2, gD = Lam + eta; minimise over s (C - gD > 0):
  g^3 l4 >= 2<w,|v|F> - |v w'|^2 - 2gD<w> - gD|F|^2 - 2gD a_k eta - C eta - d^2/(C - gD) - 3.5 g0^2 |u_h|^2,   0 <= eta <= eta0.                 (3)
The right side depends on eta alone. All constants are one-dimensional integrals of elementary functions, J and T (complete elliptic integrals).
Explicit choice, t = E - 1: w = -0.09 + 0.27t + 0.09t^2 + 0.025t^3 (E < 1), w = -0.81 + 0.65t + 0.72e^{-t/2} (E > 1); a_k = 0.1125, b_k = 0.466 t/(t+2)^{3/2}.
**Step 7, D(g0) from above.** For any p with (v + Lp) =: r free of Hermite level 0: D = <v,p> - <Rp,r> - <Re,r>, |<Re,r>| <= <r,N^-1 r>/g. p = solver output, level 1 replaced by an exact multiple of e^V (kills level 0). Arb:
gD(0.05) <= 0.19136494, gD(0.1) <= 0.22141187 (certD.py), and gD(0.0125) on the grid 64 x 1000: see the last line of out_certD.txt

## Numbers
- cert_low.py (Arb, monotone cells; 1 s; out_cert_low.txt): bound (3) on 2000 eta-cells: >= 0.01280 (g0 = 0.1), 0.04621 (0.05), 0.07677 (0.0125). certD.py: out_certD.txt.
- Float cross-check by a different quadrature (worst.py, design.py, check_params.py): <w,|v|F> 0.09102, <w> -0.25384, |vw'|^2 0.10570, d1 0.16705, d2 0.13624, Lam 0.128850; Lam4 = 0.14007 is reproduced.
- truecheck.py (every inequality with the TRUE phi1, phi2, g = 0.1, 0.05, 0.0125): identities (2) hold to 6e-5, shell orthogonality to 2e-5 (interpolation level); right side of Step 1 before choosing w:
  0.25804/0.22107/0.17855 against g^3 l4 = 0.26555/0.22321/0.17871; bound (1) with this w: 0.2060/0.1884/0.1633. No wrong-side value anywhere.
- NUMERICAL: with these estimates the bound turns negative between g0 = 0.1 and 0.15. The loss is in Steps 4-5 (Cauchy-Schwarz), not in Step 1.
## Gaps
- Read by a referee session of the same model; see the corrections at the end. Standing facts used: existence/regularity of phi1, phi2 in the hypoelliptic space, (P), analyticity of Theta (015, Steps 0 and 3); flux lemma (009).
- The g0 = 0.0125 line needs gD(0.0125) <= 0.15841: last line of out_certD.txt (a coarser grid 48 x 640 gave only 0.158738).
- To close all frictions, the middle interval must reach up to where Theorem E of 010 starts (8.96) and down only to 0.1. Correctness of those parts is not checked here.
- Weakest step: Step 5 (the only place with many small hand estimates; margin 0.0128 at g0 = 0.1, a comfortable 0.046 at 0.05). Quote g0 = 0.05 if a safety margin is wanted.
## Dead ends
None pursued. Theorem D of 010 fails at low friction because it keeps the odd part of phi2 and drops -A Y A (size 1/g); eliminating the ODD part and testing with functions of E, for which that term vanishes, removes the problem.

## Corrections after the first referee (main session, 2026-12-24)
- ⚠ CORRECTION, Step 5, boundary terms: "u_2 = 0 at both ends" alone is not enough. u_2' = -sin(x) z' with z' bounded gives u_2 = O(x^2) at both ends, so u_2^2 = O((1-|Y|)^2), which is o((1-|Y|)^(3/2)).
- ⚠ CORRECTION: the "numerical best constant 3.99" is wrong; a Ritz bound gives at most 3.802 (referee/lemma.py). The proof uses 3.24 and is not affected.
- Step 2: P and f are taken in the hypoelliptic space.

## Appended 2026-12-24 (nothing above changed)
Step 5 can be replaced by a sharper and shorter Step 5' (family/REPORT.md): the first Hermite component of phi2 is known explicitly from the flux lemma, so the Hardy lemma, the split of z_2 and u_h are not needed. With it the design value of the
bound at A = 1, g0 = 0.1 rises from 0.014 to 0.032. The family certificate contains A = 1 at g0 = 0.1, so that case now rests on two different versions of Step 5.
