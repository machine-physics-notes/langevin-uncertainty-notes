# Agent L2, family: V = A cos x at low friction, and a criterion for general V (AI-generated, Claude Opus 5.6, 2026-12-24; not peer reviewed; the criterion for general V and Step 5' were read by a referee session, `../../referee3/REPORT.md`; the cells of this folder were not)
## Result
**PROVED (computer-assisted): l4(g) > 0 for all 0 < g <= g0(A) and EVERY A in [0.5, 2], with g0 = 0.1 for A in [0.5, 1.3], 0.05 for [1.3, 1.7], 0.025 for [1.7, 2]; there g^3 l4 >= 0.0019, 0.00085, 0.00054
(and >= 2 per cent of its g -> 0 limit in every cell).** The middle certification must therefore reach down to g = 0.05 for A in [1.3, 1.7] and to 0.025 for A in [1.7, 2].
Second (section "General V"): an explicit eta*(V) > 0 for every nonconstant smooth periodic V, even or not, any number of wells, such that g0 D(g0) - Lam <= eta* implies l4(g) > 0 for all 0 < g <= g0. PROVED by hand.

## Proof for V = A cos x
Steps 1-4 and 7 of ../REPORT.md hold for every V (E > A running, |E| < A trapped; J_A(E) = sqrt(A) J_1(E/A), likewise the trapped action). Only Step 5 used A = 1. It is REPLACED by a sharper one:
**Step 5'.** In Step 1 keep level 1 of o2 exact instead of minimising over it. With O = g^2 o2 the level-1 part of  <psi_o,N^-1 psi_o>-type cost is  cost1 = 2<u,O_1> - |O_1|^2,  u = e_0 + sqrt2 e_2, and
the rows n = 3, 5, .. stay as they were. Level 0 of g N e2 - A o2 = psi_e and (A f)_0 = e^V (e^-V f_1)' give (e^-V O_1)' = -g gD (I0 - e^-V), I0 = I0(A) (flux lemma, psi_e level 0 = D(I0 e^V - 1)). So
O_1 = e^V (k - g gD K), K(x) = int_0^x (I0 - e^-V), k an unknown constant. V even: u and K are odd in x, so <u,e^V k> = (k/Z) int u dx = 0 and |O_1|^2 >= (g gD)^2 (1/Z) int e^V K^2.
Let P' = K, P even, with a free constant c. By parts with u' = g h - A sin(x) z_2, h = gD I0 e^V - 1:  2<u,O_1> = (2 g gD/Z) int u' P. Hence
  cost1 <= 2 g gD k1 |z_2| + g^2 gD [ (2/Z) int hP - gD (1/Z) int e^V K^2 ],   k1^2 = (1/Z) int (P A sin x)^2 e^V.
No Hardy lemma and no square of |u| any more: this removes the weakest step of ../REPORT.md, also for A = 1.
Rows n >= 3 with weights t3, t5, 1, 1, ..: <= C y + gD|e|^2, C = max[(1+t3)/2 - Lam/2, (1+1/t3)/3 + (1+t5)/4 - Lam/4, (1+1/t5)/5 + 1/3 - Lam/6, 2/7 + 1/4]; C is about 0.92 to 1.01.
With 2m sqrt(y) <= m^2/th + th y, m = g gD k1, and max over 0 <= s <= sqrt(eta):
  g^3 l4 >= 2<w,|v|F> - |v w'|^2 - 2gD<w> - gD|F|^2 - 2gD a_k eta - (C+th) eta - max_s[2ds - (C+th-gD)s^2] - m^2/th - (g^2 gD [..])_+,  d = d1 + gD d2, gD = Lam + eta, 0 <= eta <= U - Lam.
Everything increases with g at fixed eta, so g = g0 is the worst. Trial functions as in ../REPORT.md with t = E - A; the 10 parameters per cell come from a floating optimiser and need no error control.
**Cells.** A is an Arb interval; elliptic tables are computed once at A = 1. g0(A) = 0.1 for A <= 1.3, 0.05 for 1.3 <= A <= 1.7, 0.025 for 1.7 <= A <= 2. U = floating gD(g0) at the left edge + 0.002 (0.0005 for A > 1.3).
**D(g0;A) <= U for all A in the cell** is certified here too (certD_family.py): Step 7 with all vectors polynomials in A - Ac. NOTHING is needed from the main session; the exact list of (cell, g0, U) is in cells_final.jsonl if you want
to certify it independently.

## Numbers
- 183 cells (cells.jsonl, out_cells.txt; 4 min), exact decimal cover of [0.5, 2]; gD(g0;A) <= U certified in 183 of 183 (cells_final.jsonl, out_finish.txt; 2 min). A cell was accepted as soon as the bound exceeded 2 per cent of Lam4, which is why
  the certified bounds are small; at a single A the design values of g^3 l4 are (out_fd2.txt):
  g0 = 0.1: 0.071 (A = 0.5), 0.059 (0.75), 0.032 (1), 0.012 (1.25), 0.001 (1.5); g0 = 0.05: 0.013 (1.5), 0.005 (1.75), 0.0017 (2); g0 = 0.025: 0.005 (2).
- truecheck2.py with the true phi1, phi2 (A = 0.5, 1, 2; g = 0.1 to 0.025): formula for O_1 holds to 3e-7, cost1 <= its bound in all 6 rows, final bound below the true g^3 l4 in all rows.
- NUMERICAL: g0 = 0.1 stops working near A = 1.5, g0 = 0.05 a little above A = 2. A = 1 alone would allow g0 up to about 0.19.

## General V (smooth, period L, not constant, finitely many critical points; not necessarily even; any number of wells)
Notation: Zf = int e^-E dx dv, Z = int e^-V dx, J(E) = int |v|dx, T = J' for E > max V, F = int_{max V}^E L/J, Lam = (2L^2/Zf) int e^-E/J dE. Functions w(E) live on the energy graph: one value for the two running branches,
one function per family of trapped orbits, continuous at every junction. Let w0 be the mean-zero solution of the reduced equation (flux on a trapped edge J_b e^-E w0' = Lam M_b(E), on the running edge 2J e^-E w0' = Lam (trapped
mass at the junction) - int (2L F - 2 Lam T) e^-E), Lam4 > 0 the reduced value (THEORY.md of 008, Theorem 1), W0(E) = e^E int_E^inf w0 e^-E' taken along the path in the graph. Put
  dW^2 = (2/Zf) int_{max V}^inf W0^2 (T - L^2/J) e^-E dE + (1/Zf) sum over trapped families int W0^2 T_b e^-E dE,   kap^2 = (Z/16) int V'^2 e^V dx,
  alpha = |F|^2 + 2 + 2 kap^2,   beta = dW + |F|,   Q0 = Lam4 - g0^2 L^2/2.
**Theorem G.** If Q0 > 0 and g0 D(g0) - Lam < eta* := [ (sqrt(beta^2 + alpha Q0) - beta)/alpha ]^2, then l4(g) > 0 for all 0 < g <= g0. Since g D -> Lam as g -> 0 (Hairer-Pavliotis; 015, Theorem A), such a g0 exists for every V.
Proof. Steps 1 to 4 of ../REPORT.md use neither evenness nor the number of wells (W0 is continuous on the graph, so a*W0 = v w0 has no jump terms; reversal of v exchanges the two running branches). With w = w0, <w0> = 0:
g^3 l4 >= Lam4 - eta|F|^2 - 2(dW + gD|F|) s - gD s^2 - <ve,N^-1 ve>, and gD <= 1. Even part: rows n >= 3 with t = 1 give <= |z_2|^2 + (7/6) sum_{n>=4}|z_n|^2. Row 1 is |u|^2, <u> = <z_2> (as <e_0> = 0), u' = g h + V' z_2,
h = gD Z e^V/L - 1. A periodic u stays within (1/4) int|u'| of its mid-value, int|h| <= 2L (g D <= L^2/(Z J0), 009 Theorem 1; J0 = int e^V), int|V' z_2| <= 4 kap |z_2|: |u|^2 <= |z_2|^2 + (kap|z_2| + gL/2)^2 <= (1 + 2kap^2)|z_2|^2 + g^2 L^2/2.
Sum with s^2 + y = eta, gD <= 1: g^3 l4 >= Q0 - alpha eta - 2 beta sqrt(eta), positive for eta < eta*; and eta(g) <= eta(g0) by Step 2. QED
What changes: V not even: u no longer vanishes anywhere and k in Step 5' does not drop out, hence the cruder kap (kap^2 = 1.77 against 1/3.24 in the even case A = 1). Several wells: only the sums over trapped families. The criterion is crude:
eta* = 0.0251, 0.0082, 0.0018, 0.0003 for A cos x with A = 0.5, 1, 1.5, 2 (out_general.txt), so g0 is of order 1e-3 (A = 1) and less for deeper wells. The optimised form (free w, b_k, a_k, Step 5') tolerates eta more than 10 times larger for A = 1.
Checked numerically only in part: for V = cos x + 0.55 cos 2x + 0.45 sin 2x the bound on |u| holds at g = 0.4 to 0.05 and gD increases with g (0.079 to 0.165), as Step 2 says.

## Gaps
Cells not refereed. Standing facts as in ../REPORT.md. A < 0.5 and A > 2 not done (no obstruction seen; g0 shrinks as A grows). The eta* values are floating point, not certified. Theorem G was not run end to end on a V with two wells.
## Dead ends
The Hardy version of Step 5 (constant 3 + 0.24 A^2 over A^2) works for all A up to 2 but needs g0 about 0.0125 at A = 2; replaced by Step 5'.

## Corrections after the third referee (main session, 2026-12-24)
- ⚠ CORRECTION, summary at the top: eta* does not depend on V alone. It depends on g0 through Q0 = Lam4 - g0^2 L^2/2, and Q0 > 0 is a separate hypothesis. Theorem G itself states this correctly; the text to quote is `../../THEOREM_G.md`.
- M_b is the unnormalised weight; the potential must not be constant; for a potential without symmetry Step 1 uses <v phi2> = 0, which holds by time reversal.
