# Referee 4 report, 016 (range of barrier heights). Model: Claude Opus 5.6 (claude-opus-5-6), fresh context, 2026-12-24.
AI-generated, not a human review. I read ../referee2/REPORT.md, ../referee/REPORT.md and part of ../referee3/REPORT.md while working (to see what was already repaired); the derivations and numbers below are mine.
Scripts: solver.py (own spectral solver, <v phi3> directly), ownF.py (formula (F) by own quadrature), dual.py (interval step), neg.py (negative controls), asymre.py, famchk.py, revf.py, cells.py, crit.py.

## Verdicts
- H1 HOLDS (given 015 for the function space, Lemma A, Lemma B, Step 1, and python-flint). No error found in F1 to F5 or in vcell.py.
- H2 FALSE = the planted claim. delta' = h_3(v) is odd, has no h_1 part, and |D h_3|^2 = 3 |h_3|^2, so 1/3 is sharp and 1/5 fails. The code uses 1/3 (co = 2s - k0 - Lb(1+beta)/3).
- H3 HOLDS in substance, with a REPAIRABLE GAP: the certificate built in the proof is not finite (gap 1).
- H4 HOLDS. check_union.py prints NO GAP on the final files: 852 middle cells (492 + 360), 73 top cells. The three edits of family.py are right. The checker has unverified links (gaps 2, 3); I closed them by hand today.

## Derivation, F1 to F5 (all done again by hand)
- F1: h_o + A e/g = v e1 - v sigma2, no h_1 part. Coefficient of b_n^2: (1+th_{n+1})/n + (1+1/th_{n-1})/(n-1) = 1/(n-1) + (n-2)/(n-1) = 1 for n >= 4, and 1 for n = 2.
  <v o1, R1> = 0 because e^{A cos x} w is constant and int R1 = 0, so the R1 term is +2 g Lam2 <R1>_w. The identity <R1>_w = g G0 + A <De1, v sin x om> follows with om w = (W+ch)/2pi and w' = A sin x w. G0 >= 0 since the I_k^2/k^2 decrease.
- F2: N_11, N_12, l, X^2 = Lam2 - l, <delta,v>, eps_i: right.
- F3: Pi(v p) and Pi(v o1) are multiples of e^{A cos x}, and |I0 e^{A cos x}|_w = 1. Lam2 - Ls = X^2 - th; the maximum of |X^2 - th| X on [0, sqrt xi] is at X^2 = th/3 or at the end: c3 is right (also when th/3 > xi, as an upper bound).
  Lam2^3 - l^3 <= X^2(Lbar^2 + Lbar l + l^2) needs l >= 0; the code checks l > 0.
- F4: <A e~, p> = 0, -<o1, A e~>/g1 = t <De1, De~>, <u, DH> = <Q, H>. Signs of c_o, c_e and all constants right. t <= 1, g <= g1 and Lam2 in [l, Lbar] are used on the correct side everywhere.
- F5: Laplace moments of nonnegative functions are completely monotone, so L'(al) lies in -L1(c) + (al-c)[0, L2(lo')]: right. Integration by parts for |p|^2 has no boundary term because q - q0 vanishes there.
  Taylor remainder: |w_k^(n)| <= I0(al), so the errors are I0 e^5/5! (value) and I0 e^4/4! (derivative), as coded.
  Tails: Bessel after m = 39; the integral beyond al z = 80 (at most about 1e-19 at al = 0.1, ball 1e-15); W beyond k = 24 (about 1e-24 at al = 3, ball 1e-20). The estimates are right.
- vcell.py, line by line = text: matrix elements of A e~, sources v E and v E^2, moments F_i, J1 to J4, XP, Pq, Pn, Ps, chib, Dch, nu, dual numbers, centre plus derivative form, all side conditions tested on the whole cell.

## Own numbers
All 21 quantities of (F), own quadrature in (x, velocity) and (x, E), against vcell. Largest difference 1.2e-9 in every case.
| cell | A used | (F) own | stored bound | true g^3 l4 at g1 | true at 0.4 g1 |
|---|---|---|---|---|---|
| s_a #2 (smallest of the 0.05 cover) | 0.103500 | 0.021089 | 0.000732 | 0.185077 | 0.265863 |
| s_e #24 | 0.908303 | 0.153580 | 0.076533 | 0.254948 | 0.218664 |
| s_c #0 | 1.027000 | 0.126860 | 0.113182 | 0.214281 | 0.181897 |
| s_d #36 | 2.985723 | 0.001512 | 0.001064 | 0.004416 | 0.003556 |
| u_d #36 (g1 = 0.1, smallest of all) | 2.965886 | 0.001318 | 0.000109 | 0.005911 | 0.004330 |
g D <= Lbar in all ten cases. dual.py: at both ends and at one inner point of four cells (s_a 2, s_b 30, s_c 0, s_d 36) my values and finite differences of 19 quantities lie inside the value and derivative balls: no violation.
17 random stored low cells evaluated again: same bound. All 73 top cells run again with the present asym.py: minlo unchanged to the last digit; truth at both ends of A (g = 4.9 and 12) above the bound in the four cells I looked at.
Middle: 63 cells against my solver at the four corners: largest minlo/truth 0.936; centre values agree to 1e-6 or better; 8 cells certified again, identical.
prove_cos.py reproduced: 0.05546, 7 cells (smallest 0.3127), 0.890775, 8 s. My solver at (A, g) = (1, 0.2), (1, 0.05), (1, 1) agrees with referees 1 and 2 to all their digits.

## Edits of family.py
- Guard 0 <= Ac - al, al > 0: right.
- alg: error of v p1 is sum_n |x_n|_1 |err_n|_1 with factor 1 (moments are <= 1 in modulus), the parts q2 x ev, q2b x ev, q2 x evb and 2 al for the weight derivative are all covered by the coded expression. Right.
- The rounding constant 24 still suffices with the fourth matrix B (at most about 15 roundings), though the comment says "3 matrices". thomas_A.py only supplies trial functions; the residual uses the matrices of ops().
- The recorded hashes of family.py, cover_family.py, thomas_A.py equal the files on disk.

## Negative controls (neg.py; cells s_a 2, s_c 0, s_d 36)
g1 x 1.2, 2, 4, 10: refused (Lbar condition) in all three. Width x 2: -0.157 / still 0.048 (legitimate) / not certified; x 4, x 8: refused. Neighbouring A below the cell: refused. Above the cell: positive and still below the truth (legitimate, Lam2 falls with A).
Changed coefficients: S x 0.7, Lb x 0.9, Ls x 0.5, e1 + 0.5: refused; e + 0.5: -108 to -264; eta1 sign: negative in all three. The changes that still pass (a1 x 1.5, c x 1.3, Lb x 1.3, S x 1.5 at A = 1) give bounds smaller than the stored one, all below the truth.

## Gaps, by severity
1. Theorem H, "finite certificate": chi0, p0, H are exact solutions of the reduced problem, that is functions, not finitely many numbers. "Continuous in the finitely many numbers, so they may be rational" covers only e~, e~1, P3 and the scalars.
   Repair, two lines: energy functions with finitely many rational parameters (piecewise polynomial on each edge, continuous, p and H zero for E <= U) are dense in W; (F) is continuous in chi, p, H in the norm |f| + |Df|, because |v chi|_* <= |chi| + |D chi|.
   Until then say "a certificate (energy functions plus finitely many numbers)". Also say in one line that smooth compactly supported functions are limits of finite Fourier-Hermite sums in Hhyp.
2. check_union.py does not close the chain by itself. (a) It never compares the recorded hashes with the files on disk, neither code nor s_/u_ files. (b) asym_A.jsonl holds no code hash and is older (18:08) than asym.py (18:28).
   (c) It reads the low end from a printed log line. Today all three are harmless: I compared the hashes and reran the 73 cells. Repair: hash checks in the script, and a code line in asym_A.jsonl.
3. The number 1/10. The low cover starts at the float 0.1, which is 5.6e-18 above 1/10; check_union.py reads "0.1" in the log as exactly 1/10. edge.py covers it, but check_union.py does not know that. Repair: mention or call edge.py there.
4. vcell.py and edge.py use `assert` for beta, beta2, c, b, ch and the lower Laplace point; verify_all.py has no guard against python -O (prove_cos.py has). Stored cells satisfy the conditions.
5. Theorem G as stated omits the hypotheses beta, beta2 > 0, l >= 0, Ls >= l and the sign condition Lbar Im^2 <= 1 for G0 (or its lower bound). They are used in F3 and checked in vcell.py.
6. No file tests Theorem G or H numerically for a potential that is not a cosine (I did not either).

## README_DRAFT.md, sentences to change
1. "For every smooth track it also gives a test": Theorem 3 needs a nonconstant V with finitely many critical points (for a flat track l4 = 0). Write "for every smooth, non-flat track with finitely many hills and dips".
2. "weak constant push cannot ... beat the thermodynamic uncertainty relation, at leading order": at leading order the relation is an equality; the sign of l4 decides the FIRST CORRECTION: ratio = 2(1 + l4 f^2/D + ...). No file is cited for it; give the line or the note.
3. "in examples g0 is about 0.001 or smaller": at A = 0.5 I get g0 about 0.0018 (g D - Lam = 0.0295 at g = 0.0025 against eta* = 0.0251), at A = 1 about 0.0010. Write "0.002 or smaller".
4. "programs that control their rounding errors": low end is ball arithmetic (Arb); middle and top are ordinary double precision with a priori bounds, which assume IEEE arithmetic and correct numpy/scipy sums. Say so, and name python-flint.
5. "one certificate of 96 integers": plus seven decimals (low/REPORT.md, Step 5).
6. "a weak potential with a second harmonic": the potential in NOTE.md has three harmonics.
7. "NCELLS" is 852. "was run inside every middle cell, every top cell and 177 of the low-friction cells": at ONE random point per cell, the low cells only at their largest friction; the comparison solver has a resolution defect up to 2.5e-3 there.
8. "each referee found it": now true for this report too (H2).
9. Terms a physicist outside the project will not know: "corrector", "dual norm", "certificate", "residual", "cell", "the usual function space", "board", "issue #5864". One explaining clause each. In Lemma A define g D and the norm |.| (L2 of the equilibrium law); say that the letter A is also the amplitude.
10. Paths low/, low_second/, prior_art.md do not exist in the working folder (low1, low2, priorart/REPORT.md); check them after the copy.
Also: low/family/REPORT.md still says "not yet read by a referee".
