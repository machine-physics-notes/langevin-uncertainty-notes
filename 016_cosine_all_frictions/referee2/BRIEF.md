# Second referee brief, 016. You get claims and documents with proofs. Your job is to BREAK them. (At least one claim is false on purpose: find it.)
Set-up: ../CLAIM.md. V = A cos x, m = T = 1, period 2 pi, constant friction g, Theta(k) = D k^2 + l4 k^4 + ...
 D1. (low/REPORT.md, low/verify.py, certificate cert_1_5_6_16.json) V = cos x: g^3 l4(g) >= 0.0554 for every 0 < g <= 1/5.
 D2. (FAMILY.md last section, asym.py) For A = 1: g l4(g) >= 0.8907 for every g >= 5, from ONE polynomial certificate that includes the limit g -> infinity.
 D3. (MIDDLE.md, FAMILY.md first section, family.py, cover_family.py) a cell [Ac-al, Ac+al] x [gc-h, gc+h] printed CERTIFIED has l4 > 0 at every point of it.
 D4. (prove_cos.py) D1, D3 with al = 0 (middle.py) and D2 together prove l4(g) > 0 for every g > 0 at A = 1.
 D5. For every A in [0.1, 3] and all g >= 4.9: l4 > 0 (cover_asym.py, asym_A.jsonl), and in addition g l4 is monotone in g on [4.9, infinity) for A = 1 and increases towards its limit 0.890775.
 D6. Lemmas A and B of low/REPORT.md hold for every smooth periodic V (not only the cosine), with sin x replaced by -V'(x) and with |q|_* as defined there.
What to do
 1. Derive every step again yourself: signs, norms, function spaces, sup over all g <= g1 (the factor t = g/g1), where the parity of V is used, the scaling s^n in D2 and whether the level-0
    residual and the levels >= 1 enter Lemma H correctly as s -> 0, the bound of ||v(1-Pi)e1||, the first order in the amplitude u including the change of the measure, the remainder bounds rem and var.
    Say for each step OK / GAP (how to repair) / WRONG.
 2. Check code against text line by line: is the bounded quantity the one in the proof; rounding bounds; weights s0^n; the triples (u^0, u^1, u^>=2); the polynomial minimisation; the union of the
    cells in asym_A.jsonl; does verify.py use only what the text says (h_3, h_1 coefficients of v(E-Ebar), Gaussian tail integrals, Bessel series).
 3. Independent numbers: your OWN solver or direct quadrature for D, l4 at (A, g) = (1, 0.2), (1, 5), (1, 50), (2.5, 6), (0.3, 1), (0.3, 0.2) and for the derivative of l4 with respect to A at two points
    (compare with the first-order coefficient in family.py / asym.py by certifying at A +- 0.01 with al = 1e-9). A bound above the truth anywhere is fatal.
 4. Negative controls: V = 0; a flipped sign in one operator; a damaged certificate; a certificate evaluated at a larger g1 than it was made for.
Rules: write only in referee2/ (copy files there if you must alter them). Do not read ../referee/ before you have your own verdicts. Use ../.venv/Scripts/python.exe. At most 2 processes (the machine is busy),
scripts under two minutes. No web, nothing sent or posted, no git. Save progress in referee2/REPORT.md (take times from the clock). Hard stop. State which model you are.
Final message: at most 25 lines: verdict per claim, the planted false claim, gaps ordered by severity, wording that claims too much.
