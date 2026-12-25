# Referee brief, 016 (fresh reader). You get claims and the documents that contain the proofs. Your job is to BREAK them.
Set-up: ../CLAIM.md (definitions; Theta(k) = D k^2 + l4 k^4 + ...). V = cos x, m = T = 1, period 2 pi, constant friction g.
Claims (at least one statement below is false on purpose; find it, and say so):
 C1. (HIGH.md, high.py)  l4(g) > 0 for every g >= 50.
 C2. (MIDDLE.md, middle.py, cover_A.jsonl, cover_H.jsonl, deep_1.txt)  l4(g) > 0 for every g in [0.0021, 1500].
 C3. (low_second/REPORT.md, low_second/cert_low.py, low_second/certD.py)  g^3 l4(g) >= 0.0128 for all 0 < g <= 0.1.
 C4. g D(g) is nondecreasing in g for every smooth periodic V, and |d_v phi_1^even|^2-type identity d(gD)/dg = 2 g |d_v e1|^2 holds.
 C5. g^3 l4(g) is nondecreasing in g on (0, infinity) and l4(g)/D(g) is nondecreasing in g on (0, 1].
 C6. Together: for V = cos x the long-time equilibrium fourth cumulant of the displacement is positive at every friction g > 0; for g >= 8.96 this was known here before (010, Theorem E).
What to do
 1. Derive every step of the three proofs yourself (integration by parts, signs, constants, which norm, where V even is used, whether the test functions are admissible: w only Lipschitz
    across the separatrix, sigma discontinuous at v = 0 on E < 1?, functions of E on E < 1; the variational characterisation in Step 2; the lemma with 3.24; level-0 and flux arguments).
    Say for each step: OK / GAP (repairable, how) / WRONG.
 2. Check the code against the text: is the quantity bounded the one in the proof? rounding bounds (gamma counts), the claim that the residual is exactly representable in the enlarged basis,
    the Bessel moments, sup over a cell of g, the polynomial minimisation, the union of the cells (gaps between neighbouring intervals!), the top cell and the bottom cell.
 3. Write your OWN independent solver (different discretisation: for example finite differences / finite elements in v, or a scaled Hermite basis, or a direct Langevin simulation) and compare
    D and l4 at g = 0.05, 0.1, 1, 10, 60, plus every constant of low2 Step 6 by your own quadrature. A lower bound above the true value anywhere is fatal.
 4. Negative control for the certification code: feed it something that must fail (a wrong sign in the friction term or in sin x, or a potential-free check V = 0 where l4 = 0 exactly) and see that it does not certify.
Rules: write only in referee/. Do not change the reviewed files. Use ../.venv/Scripts/python.exe (numpy, scipy, python-flint, mpmath, numba). At most 4 processes, scripts under two minutes.
No web, nothing sent or posted, no git. Save progress as you go in referee/REPORT.md. Hard stop. State which model you are. Final message: at most 25 lines: verdict per claim, the planted false
claim, gaps ordered by severity.
