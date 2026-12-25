# Referee 2 report, 016. Model: Claude Opus 5.6 (claude-opus-5-6), fresh context, 2026-12-24. ../referee/ was not read.
Scripts: own.py (own solver: complex Fourier x Hermite, ground-state transformed, three solves, <v phi3> directly), w/t1..t5.py, w/nc.sh, un.py.

## Verdicts
- D1 PROOF OK (given existence/uniqueness in Hhyp, 015). verify.py: 0.0554690 reproduced; true g^3 l4(0.2) = 0.3376046.
- D2 OK: minlo = 0.890775398807 < limit 0.8907754618.
- D3 OK for A >= 0. For Ac < 0 the constant 1/K <= exp(2A) is wrong and the code does not refuse (GAP 2).
- D4 OK: 7 cells + 2 ends overlap (0.16465 < 0.2; 5.0525 > 5).
- D5 FIRST HALF OK (73 cells, G0 = 4.9, no hole, all minlo > 0; 10 cells rerun identically). SECOND HALF **FALSE = the planted claim**: g l4 is above its limit and DEcreases:
  0.900251 (4.9), 0.899869 (5), 0.893016 (10), 0.891334 (20), 0.890865 (50), 0.890798 (100), limit 0.8907755. The D2 certificate itself refutes it: value 0.899869 at g = 5 with error 6.3e-8.
  Monotone decrease is seen numerically, it is not proved by any file.
- D6 OK: the two proofs use only the antisymmetry of A, R A R = -A and the equations. Checked on V = cos x + 0.3 cos 2x + 0.7 sin 2x - 0.4 sin 3x: 200 random e, remainder identity to 1e-7, slack > 0, B(i) to 1e-16.
  Solvability of Phi3 needs <v Phi2> = 0; for V without parity this comes from time reversal, <v Phi2> = -<R Phi1, v Phi1> = 0, and the text does not say so. Step 2 (not claimed general) does use that V is even.

## Steps, derived again
OK: Step 1; Lemma A expansion; Lemma B(i),(ii), t = g/g1 <= 1; (2a) coefficients 1.7, 1.667, 0.733 (actual ratio at g = 1.5: 0.877); (2b) including the sign of W, G0 >= 0 (checked: 0.2798706105 both sides);
Step 3 (A p = 0 because the saddle is at v = 0, <Do1,Dp> = <v,p>, Lam2 = l + X^2); signs of c_o, c_e; completing squares; |p|^2, |Dp|^2, <v,p>, <p,v(E-Ebar)>; |om'|^2 = 0.06917455783; h_3 and h_1 coefficients.
OK: M1 (Bochner, V'' >= -A), Gam; M2; M3; Lemma H; scaling s^n, row 0 divided by s, true residuals s^(n-1) rho_n and s rho_0, all bounds bounded up to s = 0 and largest at s0 = 1/G0; all nine error terms of asym;
r'(0) = -al(cos x - <cos x>), |r-1-u r'(0)| <= 2 al^2 e^{2al}; rem, var; triples; polynomial minimisation (linear in u, value - w|q'| - w^2/2 sup|q''|).
Code = text for verify.py, asym.py, family.py, middle.py apart from the items below.

## Gaps, by severity
1. ALL checks are Python `assert`. With `python -O` or PYTHONOPTIMIZE set they vanish: verify.py with the invalid Lbar = 0.0001 prints "0.06779 positive: True"; prove_cos.py with a top piece at -2.4e16 prints "ALL CERTIFIED".
   Repair: raise SystemExit, or refuse to run if not __debug__. (Normal runs are not affected.)
2. family.py / asym.py accept Ac < 0: Gam(A = -1) = 3.9 against 34.9 at A = +1. Repair: refuse Ac < 0 or al < 0. No cell in use is affected (all A >= 0.1).
3. family.py, "alg": the rounding error of V p1 is multiplied by ge (about 1e-11 in place of 1), and that of the u^1 part VP1[i,1] is missing. middle.py has it right. Missing amount 4e-14 to 1.3e-12 in four cells, 1700 to 5000 times below alg.
   So no cell is endangered, but the bound is not the one stated. Repair: drop ge there and add the u^1 part.
4. The residual test cannot see an error in the operator itself: with A sin x -> -A sin x in ops() the program still prints CERTIFIED (l4 = 0.9525 instead of 1.2112). Same for a flipped B. Only reading and an outside solver test this; quote that comparison in the note.
5. family.py was changed at 18:14 (key gDup added) while the covers were running; freeze a hash with the results. NOTE.md is out of date against prove_cos.py (0.1/low2, 1500, HIGH.md).

## Numbers (own solver, two resolutions, agree to 13 digits or better)
| A, g | g D | l4 |
|---|---|---|
| 1, 0.2 | 0.268187598 | 42.2005783734 |
| 1, 5 | 0.613214520 | 0.17997373944 |
| 1, 50 | 0.623749019 | 0.01781729447 (one resolution) |
| 2.5, 6 | 0.087931250 | 0.04543617548 |
| 0.3, 1 | 0.926884376 | 0.37489208626 |
| 0.3, 0.2 | 0.783879348 | 44.9495896161 |
d l4/dA: (1, 0.5) certificate -3.87431551, own (Richardson) -3.87431551; (0.3, 1) 2.130293923 / 2.130293923; (2.5, 6) -0.0657440345 / -0.0657440403 (plain difference); (1, 5) 0.0811012729 / 0.0811013026 (plain). asym.py gives the same as family.py.
Fuzz: 26 random family runs and 22 random asym runs, poor resolution included: |certificate polynomial - truth| <= err + var always (largest ratio 0.021), never minlo > truth. 60 random stored family cells: minlo/truth <= 0.971.

## Negative controls
V = 0: FAIL in both programs (minlo -6e-12, -1e-12). Sign flipped in the solver only: FAIL (-3.5e6). Flipped in solver and residual: CERTIFIED (gap 4). Damaged e: bound -2.74, positive False. Damaged e1: assertion.
Certificate used at g1 = 1/4, 3/10, 2: assertion L < Lbar fails.

## Wording that claims too much
"Long excursions are ALWAYS more common": the result is the sign of the fourth cumulant rate as t -> infinity, nothing at finite t. "Nothing numerical is left" (low1): add "given 015 Steps 0, 3 and python-flint, numpy rounding model".
"every A in a range" must carry the range (0.1 <= A <= 3, and g >= 4.9 for asym_A). Low end is A = 1 only.
