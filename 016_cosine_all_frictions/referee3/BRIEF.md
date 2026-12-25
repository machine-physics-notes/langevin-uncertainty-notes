# Third referee brief, 016 (the general theorem). Your job is to BREAK it. (One claim is false on purpose; find it.)
Set-up as in ../CLAIM.md, but with a GENERAL smooth, nonconstant, periodic potential (period L, finitely many critical points), sin x replaced by minus its derivative. Documents: ../low_second/REPORT.md (Steps 1 to 4, 7)
and ../low_second/family/REPORT.md (Step 5', the section on general potentials, Theorem G). Background: (note 008)/THEORY.md, (note 015)/PROOF.md, (note 009)/prover/proof.txt (flux lemma, Theorem 1).

- E1. Theorem G as stated: eta* is explicit, and if Q0 > 0 and g0 D(g0) - Lam < eta*, then l4(g) > 0 for all 0 < g <= g0.
- E2. For every nonconstant potential such a g0 > 0 exists.
- E3. The even-part estimate |u|^2 <= (1 + 2 kap^2)|z_2|^2 + g^2 L^2/2, kap^2 as defined there, holds for every potential (also not even, several wells).
- E4. Step 5' (cosine potential of strength A): cost1 <= 2 g gD k1 |z_2| + g^2 gD [ (2/Z) int h P - gD (1/Z) int e^V K^2 ].
- E5. In Theorem G the condition on g0 D(g0) may be replaced by g0^3 l4(g0) > 0 alone (positivity at one friction implies positivity at all smaller frictions).

What to do
1. Derive every step yourself for a general potential. Step 1 with w on the energy graph; Step 2 (monotone g D); Step 3 (splitting o = sigma F + r for several wells and a non-even potential); Step 4 with w0 and W0 on the
   graph (jumps at junctions? continuity? is a*W0 = v w0 true weakly across the separatrices when there are several saddles at different heights?); whether the choice w = w0 gives exactly Lam4; the definition of the flux
   on each edge of a tree of trapped families with junctions below the highest maximum; the rows n >= 3; gD <= 1; the final sum.
2. Test numerically with your own solver on at least two potentials, one of them not even, with TWO wells of different depth and saddles at different heights: every inequality with the true phi1, phi2, then Theorem G
   end to end (compute eta*, find g0, compare l4 with the bound at several g <= g0).
3. Say whether anything in the statement must be weakened, and give the exact corrected wording.

Rules: write only in referee3/. Do not read the folders of the other referees. Use ../.venv/Scripts/python.exe. At most 2 processes (the machine is busy), scripts under two minutes. No web, nothing sent or posted, no git.
Save progress in referee3/REPORT.md, times from the clock. Hard stop. State which model you are. Final message: at most 25 lines with the verdict per claim, the planted false claim, gaps by severity.
