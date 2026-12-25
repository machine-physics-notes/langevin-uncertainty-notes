# Fourth referee brief, 016 (the range of barrier heights). Your job is to BREAK it. (One claim is false on purpose; find it.)
Set-up as in ../CLAIM.md with sin x replaced by A sin x (potential A cos x). m = T = 1, period 2 pi, Theta(k) = D k^2 + l4 k^4 + ...

- H1. ../low/family/REPORT.md, steps F1 to F5, vcell.py, verify_all.py, the stored cells s_*.jsonl: g^3 l4 > 0 for every A in [0.1, 3] and every 0 < g <= 0.05. (Lemma A, Lemma B and Step 1 of ../low/REPORT.md
  have already been confirmed by two readers; take them as given.)
- H2. In F3 the bound |delta'|^2 <= |D delta|^2/3 may be sharpened to |D delta|^2/5 for every odd delta' without h_1 part.
- H3. Theorem H there (for every nonconstant smooth potential with finitely many critical points a finite certificate exists for some g1 > 0).
- H4. ../cover_family.py with ../family.py (text: ../MIDDLE.md, first section of ../FAMILY.md): each recorded cell in fam_1.jsonl and fam_2.jsonl certifies l4 > 0 on its whole rectangle; ../check_union.py proves that, together with
  asym_A.jsonl (g >= 4.9) and H1, the set [0.1, 3] x (0, infinity) is covered. (The runs may still be writing when you start; the check is run at the end.) family.py was edited after the second referee read it: guards for
  Ac < 0, the rounding term `alg` (error of v p1 now with factor 1 and with the first-order part), the fast solver thomas_A.py (only residuals enter the proof). Check that those edits are right.

What to do
1. Derive F1 to F5 yourself: every sign, constant, sup over Lam2 in [l, Lbar], sup over all g <= g1; the h_1 component argument in F3; the monotonicity and convexity argument used for the second derivative in F5; the Taylor
   remainder of the certificate sums; the tails that are "stated, not computed". Then read vcell.py line by line against the text: does it bound the quantity (F)? Are interval endpoints, dual numbers and the cover check right?
2. Independent numbers: for at least four stored cells (small A, A near 1, A near 3, and the cell with the smallest bound) evaluate every term of (F) at one A inside the cell with your own quadrature and your own sums and compare; and
   compare the final bound with g^3 l4 from your own solver at g = 0.05 and at one smaller g.
3. Negative controls: a certificate used at a larger g1, on a wider cell, with one coefficient changed, for a neighbouring A.
4. Read ../README_DRAFT.md as a hostile reader: every sentence that claims more than the documents prove, every number that does not match a file, every unclear word for a physicist outside this project.
Rules: write only in referee4/. Use ../.venv/Scripts/python.exe. At most 2 processes (the machine is busy), scripts under two minutes. No web, nothing sent or posted, no git. Save progress in referee4/REPORT.md, times from
the clock. Hard stop. State which model you are. Final message: at most 25 lines with the verdict per claim, the planted false claim, gaps by severity, sentences of the README to change.
