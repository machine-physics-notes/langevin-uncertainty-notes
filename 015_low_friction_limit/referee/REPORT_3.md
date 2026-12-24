# Third referee report: Theorem F (end of Step 7), the page and the board note

By a session of Claude Opus 5.6 (Anthropic), 2026-12-24, on version 5 of `PROOF.md`. It had not seen the work before. The report is given in its own words; only its layout is ours, and the folder of its programs is named `theorem_F/` here.
Every point has been answered in the present texts (version 6); the stronger form of Theorem F under "What could be better" was derived again and is now the theorem. The files `issue*.json` that its last check used are copies of public issues and are not
included. `README.md` means the page of this note and `board_note.md` a planned message to a public problem board.

**Verdict:** publish after fixes.

Theorem F is correct: I derived it from the statement alone by another route (tilted forward operator, D from the leading eigenvalue), confirmed it in exact fractions with my own code, and confirmed it numerically with my own solver on two potentials that are not in the text. Its proof holds line by line except for one missing remark (<hV>_F = O(F^-2)), and Lemma 4 with (b) and (d) does carry over with constants independent of F. Two sentences about how strong the drive must be are false in general: README part E ('the drive needed for that grows like 1/g') and the condition 'm < 0' with the two-term balance in PROOF.md, both with explicit counterexamples. The board note credits GPT-6 with checking all of Step 7, although by the project's own record Theorem F was added after that check. All numbers for parts E and F agree with the stored outputs and with my own solver, and the AI origin is clear in the first lines.

## Problems found

**1. must fix** (README.md, part E)

> If friction varies without this correlation, a fixed profile gives Q above 2 in the end, when the drive is strong enough; at low friction the drive needed for that grows like 1/g.

The second half is false in general and stronger than PROOF.md, which states it only for m < 0. Counterexample 1 is the README's own example with the sine reversed: V = 1.5 cos x, c = 1 - 0.7 sin x (<cV> = 0, m = +0.525). My solver gives Q > 2 at every force scanned, F = 1.5 to 384, for g = 0.4, 0.2, 0.1, 0.05, so no growing drive is needed. Counterexample 2: V = cos x, c = 1 + 0.9 cos 2x (m = 0), same result. A rate 1/g is not proved for any profile; Step 6 itself calls the corresponding balance 'a rule of thumb and not a theorem'.

*Repair asked for:* Replace by: 'If friction varies without this correlation, a fixed profile gives Q above 2 in the end, when the drive is strong enough. For the profiles of D that break the relation, the drive needed for that grows without bound as g -> 0 (like 1/g, by a rule of thumb in PROOF.md). So in D it matters that the friction goes to zero first.' The unbounded growth for those profiles does follow from D and E together.

**2. must fix** (PROOF.md, Step 7, paragraph 'Next order')

> if <cV> = 0 and m < 0, the drive needed for the final sign grows like 1/g (the two terms balance at F = 8 |m|/(g <C^2>)).

At F ~ 1/g the F^-4 term 4(3<V^2> - <cV^2>)/F^4 has the same size as the two terms kept; Step 6 says so itself. So m < 0 is not sufficient. Counterexample: V = cos x, c = 1 + 0.15 sin x + 0.8 cos 2x has <cV> = 0 and m = -0.045. The text predicts a sign change at gF = 3.95, but Q/2 - 1 is positive at all 28 forces scanned for each of g = 0.4, 0.2, 0.1 (smallest (Q/2-1)F^2/g^2 = +0.081). In the text's own example (V = 1.5 cos x, c = 1 + 0.7 sin x) the balance gives gF = 17.14, while the last sign change is at gF = 14.73, 14.67, 14.65, 14.64 for g = 0.5, 0.3, 0.2, 0.1.

*Repair asked for:* Write: 'if <cV> = 0 and g is small, three terms have the same size at fixed f = gF, and the sign is that of <C^2> f^2 + 8 m f + 4 (3<V^2> - <cV^2>) (a rule of thumb, as in Step 6). The drive needed for the final sign grows like 1/g if this has a positive root, that is if 3<V^2> < <cV^2>, or if m < 0 and 4 m^2 > <C^2>(3<V^2> - <cV^2>). In the example below the roots are gF = 2.51 and 14.63.'

**3. must fix** (board_note.md, first paragraph)

> GPT-6 in OpenAI Codex checked Steps 5 to 7 of the proof, repaired one lemma and proposed one of the theorems

Theorem F and the 'Next order' paragraph are part of Step 7 and were added in version 5. According to the head of PROOF.md, Codex checked version 4, before they existed. The list 'Who checked what' in README.md does not mention a Codex check of F either. Theorem F is one of the two displayed formulas of the board note, so the reader is told of a check that the project's own record does not contain. The later sentence 'The proofs were written and checked by these two AI systems' has the same problem.

*Repair asked for:* Write: 'GPT-6 in OpenAI Codex checked Steps 5 to 7 except Theorem F, which was added later and was checked by a further session of Claude Opus 5.6'. If Codex did check F later, record that in PROOF.md and README.md.

**4. should fix** (README.md, 'Who checked what', together with the second bold line at the top)

> Theorem F was written after this report, from an observation in it.

The top says 'Written and checked by these AI systems', but the list names nobody who checked the proof of Theorem F. A reader has to notice the gap alone.

*Repair asked for:* Add a line saying who checked Theorem F (this review: own derivation, own exact expansion, own solver), or say plainly that its proof has had no separate check.

**5. should fix** (PROOF.md, proof of Theorem F, the 'note that' sentence and the sum for 2 <c phi_z>_F)

> for the last two note that <z^2 h>_F, <kV'>_F and <kh>_F are O(F^-2) and <zk>_F = -<kV>/F + O(F^-2)

One term is dropped without a word. The product of h/(gF) with -V/F^2 gives -<hV>_F/(g F^3). Formula (3) only gives <hV>_F = O(1/F), and then this term would be of order F^-4, the order that is being summed. It is in fact O(F^-5), because hV has circle average 0 and so <hV>_F = O(F^-2). I measured <hV>_F F^2 = 0.1171 (g = 0.8) and 0.1138 (g = 2) at F = 160 for a generic profile, so it is not zero. The result is right; the written proof has a hole here.

*Repair asked for:* State one general rule: 'for a function R(x) with circle average 0, <R>_F = O(F^-2) (use f with f' = R)'. This covers <kV'>, <kh>, <hV> and <M>. Then add: 'so the product of h/(gF) and -V/F^2 contributes only O(F^-5)'.

**6. should fix** (board_note.md, end of part 2; README.md, end of part F)

> It shows that a proof has to use that assumption, and at strong drive to relative precision 1/F. / A proof for constant friction has to use that the friction is constant, and to this precision.

1/F is not the precision a proof needs. By the rule of E, a variation correlated with V breaks the relation already at relative size 1/F^2: friction g(1 + b V/F^2) gives Q/2 - 1 = (8 - 4b)<V^2>/F^4 + O(F^-5), negative for b > 2. I derived this by hand, confirmed b = 4 in exact fractions for 6 random profiles, and confirmed b = 1, 2.5, 4 with my solver (for g = 1.3, F = 80: +4.015, -1.988, -7.990 times <V^2>, rule +4, -2, -8). An argument that used constancy only up to errors much smaller than 1/F would still be wrong.

*Repair asked for:* Write: 'to relative precision 1/F^2: friction g(1 + b V/F^2) with b > 2 breaks the relation as well'. Keep Theorem F as the statement about uncorrelated friction, where 1/F is the size used.

**7. should fix** (board_note.md part 2; README.md introduction, part D and part F; PROOF.md Step 6 'First cases')

> Zero correlation does not help / two rules with explicit numbers for strong drive at a fixed friction (parts E and F) / at a fixed friction see part F / At a fixed friction the restriction disappears: uncorrelated friction can break the relation for every V that is not constant

In Theorem F the friction profile changes with the drive; only its average is fixed. For a fixed profile that varies with zero correlation, Theorem E says the opposite: the relation holds at strong drive at every friction. In the board note the formula with Cov(c,V) = 0 gives a positive value, and 'Zero correlation does not help' follows a few lines later, so a new reader will see a contradiction. PROOF.md says 'In F the friction profile changes with the drive' only at its very end, and README.md never says it.

*Repair asked for:* Say 'at a fixed average friction, with a profile that changes with the drive' in all these places. In the board note: 'A fixed profile without correlation gives Q > 2 in the end, but zero correlation alone does not help if the profile may change with the drive: ...'. Add the sentence from PROOF.md to 'What this is not' in README.md.

**8. cosmetic** (PROOF.md, proof of Theorem F, second sentence)

> For large F, c lies between 1/2 and 3/2, so (b), Lemma 4 and (d) hold with constants that do not depend on F

The claim is justified, but the bound on c alone is not the full reason. The force U and the speed v also contain C.

*Repair asked for:* Add: 'and g C = k/F, so U = -V' + g k/F and v - F - z = -k/F are bounded by numbers that do not depend on F'.

**9. cosmetic** (README.md part F, board_note.md part 2, PROOF.md Theorem F)

> a variation of the friction of relative size 1/F is enough to break the relation

The relative size is 4|V'|/(gF), so at small g it is not small unless F is much larger than 4 max|V'|/g; the profile is not even positive before that.

*Repair asked for:* Write the profile as g(1 - 4 V'(x)/f) with f = gF the driving force: the friction is raised by four times the ratio of the potential's force to the driving force. A physicist will grasp this at once.

**10. cosmetic** (expansion_exact.py, usage line, and README.md 'confirms all coefficients of E and F')

> usage: python expansion_exact.py [number of random cases, 4]

The stored output has 6 cases, so it comes from 'python expansion_exact.py 6'; the default call prints only 4. Also, the test for Theorem F does not check separately that the F^-2 and F^-3 terms of <v>/F and of g D vanish, only those of the ratio. My own code checks them and they do vanish.

*Repair asked for:* Name the call with 6 in the usage line, and add v[1:4] == D[1:4] == [0, 0, 0] to the tests ok4 and okF.

**11. cosmetic** (README.md, top; board_note.md)

> No physicist has checked it.

The end of README.md says the stronger and clearer 'No person has checked any of this'. The top should say the same. In addition, 'note 008' and 'note 009' mean nothing to a new reader without a link, and the board note still contains the placeholder LINK.

*Repair asked for:* Write 'No person has checked it' at the top of both texts, link notes 008 and 009, and fill in the pinned link.

## Statements to judge

Some of these were made false on purpose, and the referee was told so, but not which. All five answers are right.

- **F1.** With the friction g - a V'(x)/F the relation fails at strong drive for every number a with 4 - 2 sqrt(2) < a < 4 + 2 sqrt(2), for every V that is not constant. **TRUE.** With h = -a V' one has k = -a V and <hV> = 0, so Q/2 - 1 = (a^2 - 8a + 8)<V^2>/F^4 + O(F^-5). The quadratic is (a - 4)^2 - 8, negative exactly for 4 - 2 sqrt(2) < a < 4 + 2 sqrt(2), and <V^2> > 0 for nonconstant V. My solver at g = 1.3, F = 160 gives, divided by <V^2>: +1.000 (a = 1), -0.711 (a = 1.3), -8.007 (a = 4), -0.718 (a = 6.7), +0.993 (a = 7). How strong the drive must be depends on a, V and g.
- **F2.** The friction g + 4 V'(x)/F breaks the relation at strong drive as well. **FALSE.** Here k = +4V, so the coefficient is <(8V)^2> - 8<V^2> = +56 <V^2>. The relation holds at strong drive with a large margin. Exact fractions give +56, and my solver converges to it for two potentials (for example 23.271 at F = 80 against 23.240).
- **F3.** The coefficient of F^-4 in Theorem F depends on the friction g. **FALSE.** The coefficient is <(k + 4V)^2> - 8<V^2> with k' = h; g does not appear, neither in this one nor in those of <v>/F and g D. My solver gives the same limit at g = 0.4, 1.3 and 2.5. The friction enters only from order F^-5 on.
- **F4.** If k is orthogonal to V, <kV> = 0, the relation holds at strong drive for this friction profile, for every V that is not constant. **TRUE.** With <kV> = 0 (and <hV> = 0, as Theorem F assumes) the coefficient is <k^2> + 8<V^2> > 0 for nonconstant V, so Q > 2 at strong drive. Confirmed in exact fractions for 6 random profiles.
- **F5.** With constant friction the mean velocity at strong drive is larger than F. **FALSE.** With constant friction <v> = F (1 - <V^2>/F^4 + O(F^-5)), which is smaller than F for nonconstant V. My solver gives (<v>/F - 1) F^4 = -0.4154 at F = 80, g = 2.5 for <V^2> = 0.415. The cited issue #6090 also has 1 - A/F^4.

## Programs run

| command | claimed | found | agrees |
|---|---|---|---|
| python -X utf8 expansion_exact.py 6 | out_expansion_exact.txt: 6 random cases, all True, 'all formulas confirmed' | identical file. The default call without '6' prints only the first 4 cases, also all True | yes |
| python -X utf8 strong_drive.py | out_strong_drive.txt | every physical digit identical; only the rounding note 'agree within 1e-15' reads 2e-15 or similar in 5 lines | yes |
| comparison of README.md, parts E and F, with the stored outputs | the 4 x 4 table; g_c = 2.108; -0.0228, +0.0143, +0.0364, +0.0612; 4.038, 4.034, 3.976; -4.027, -4.025, -4.002; 0.946 and 1.108 | all agree with the stored outputs after rounding, and so do the numbers of Step 7 in PROOF.md | yes |
| python -X utf8 theorem_F/my_table.py (my own solver, two grids) | the same numbers of E and F | all reproduced to every printed digit, e.g. Q/2 = 0.94624837 and 1.10827006 for the example at F = 4 | yes |
| python -X utf8 theorem_F/my_solver.py (my own solver, V = 0.7 sin x - 0.5 cos 2x + 0.3 sin 3x and V = exp(sin x) + 0.4 cos(2x+1), g = 0.4, 1.3, 2.5, F = 20, 40, 80) | Theorem F: (Q/2-1) F^4 -> -8<V^2> for h = -4V', with parts +3<V^2> and -5<V^2> | first potential, g = 1.3: -3.4988, -3.3642, -3.3310 against -3.3200; second, g = 1.3: -5.8688, -5.6540, -5.6013 against -5.5839; both parts converge as well | yes |
| python -X utf8 theorem_F/my_expansion.py 6 (my own exact expansion) | Theorem F for general h with <hV> = 0: <v>/F, g D and Q/2 | exact equality in 6 random cases, including the vanishing of all terms of order F^-1 to F^-3 | yes |
| python -X utf8 theorem_F/my_cd.py (my own solver) | README, C: 0.97700, 0.97706, 0.97710, 0.97712 and 1.0270; D: +0.000534 and +0.000022, -0.000027, -0.000039 | all reproduced | yes |
| python -X utf8 theorem_F/my_lowg.py and theorem_F/my_cross.py (my own solver) | README E: 'at low friction the drive needed for that grows like 1/g'; PROOF.md: the same for m < 0, with balance at gF = 8\|m\|/<C^2> | not true for V = 1.5 cos x, c = 1 - 0.7 sin x, nor for V = cos x, c = 1 + 0.9 cos 2x, nor (m = -0.045) for V = cos x, c = 1 + 0.15 sin x + 0.8 cos 2x: Q > 2 at every force scanned. In the text's example the last sign change is at gF = 14.64 (g = 0.1), not 17.14 | no |

## Its own checks

All my programs and outputs are in `theorem_F/` .

(1) On paper, before reading the proof: I used the forward operator in u = v - F, tilted with exp(sY), removed the factor exp(s A/g), and expanded in 1/F to fourth order. With W = V + k the drift term is (-<W^2> + <kW>)/F^4 = -(<V^2> + <kV>)/F^4. The s^2 term of the eigenvalue is 8<W^2> - <WV> - 9<kW> + <kV> + 2<k^2> = 7<V^2> + 7<kV> + <k^2>, after all terms with <W^3>, <G^2> and <hWG> cancel. The ratio gives <(k+4V)^2> - 8<V^2>. This is the statement of Theorem F.

(2) The same expansion in exact fractions (my_expansion.py), 6 random V, h, g: exact agreement, including h = -4V' (-8, +3, -5), h = +4V' (+56) and <kV> = 0.

(3) My own solver (sparse, plain variable u, D from the second-order perturbation of the forward operator), on two potentials that are not in the text: convergence to the rule at g = 0.4, 1.3, 2.5.

(4) Every intermediate number of the proof for a profile h that is not a multiple of V', at g = 0.8 and 2 and F up to 160 (my_pieces.py): <zV>_F, <V>_F, <zh>_F, <h>_F, <c>_F - 1, 2<c phi_z>_F, <c phi_z^2>_F, r_3 and g D - 1 all converge to the values in the text.

(5) The F^-3 terms of Theorem E (-g m, 7 g m + 2 g^3<C^3>, 8 g m + 2 g^3<C^3>) for a new profile: confirmed.

(6) A scan at low friction for profiles with <cV> = 0, which gave the counterexamples in the problem list.

(7) The public issue #6090 was read: it states 1 - A/F^4 and 1 + 7A/F^4, so the credit to F.-Y. Kuang is right. Issue #6313 does list the one step as not proved.

## Followed line by line and found right

Theorem F and its proof, line by line: G_1 and G_2; chi_1 = V, chi_2 = -zV, chi_3 = z^2 V - g z M + function of x; r_0 = r_1 = 0, r_2 = <kV'> = 0, r_3 = g(<V^2> + <kV>); the solvability condition and alpha_4' = 6<V^2> + 3<kV>; the stationary means of zV, V, zh, h; the sum for g D - 1 (apart from the missing remark on <hV>_F); the ratio.

Carry-over to a friction that depends on F: justified. (b) needs only bounds on U and c. Lemma 4 uses only g, L, r, bounds on U, two-sided bounds on c, and v/F between 1/2 and 2; all of these are uniform because g C = k/F and c = 1 + h/(gF). In (d) the functions chi_k stay independent of F because G_2 is put into the recursion.

The sentence 'for every V that is not constant, at every friction g and every strong enough drive, there is a friction profile ...' is exactly what is proved, for smooth V, with 'strong enough' depending on V and g, and with a profile that depends on the drive.

Theorem E: the change of variable, formulas (1) and (2), the moments, the proof of Lemma 4 with its three parts, the error estimate in (d), and all coefficients in (e). The numbers of parts C, D, E and F in README.md. It is clear at once which AI models made the texts and that they are not peer reviewed. I found no private detail in the files.

## Not checked

Steps 0 to 6 beyond what Step 7 and the README sentences need. The README table for part A and the files PREDICTION.md, prior_art.md, sign_test.py, full_sign.py and referee/, which are not in my folder. The standard facts used at one fixed F (positive smooth transition density, exponential forgetting in the weighted norm), which I took as known. The proof inside #6090 and the statement that its sections 2 to 4 contain a uniform bound and an expansion of the same kind. The other literature credits and search counts. The three-term rule at fixed gF is formal plus numerical, not proved. All my numerical results are floating point on one or two grids, without interval arithmetic.

## What could be better

1. The right precision is 1/F^2, not 1/F. For friction g + h/F + g eta/F^2 with <h> = <eta> = <hV> = 0 and k' = h:
Q/2 - 1 = [<(k+4V)^2> - 8<V^2> - 4<eta V>]/F^4 + O(F^-5).
In particular friction g(1 + b V/F^2) gives (8 - 4b)<V^2>/F^4 and breaks the relation for every b > 2 and every nonconstant V.
The proof is the one of Theorem F with G_3/F^2, G_3 = -g E d_x + g^2 E d_z + g eta d_z^2, E' = eta, <E> = 0. For h = 0 it gives r_3 = g(<V^2> - <eta V>), alpha_4' = 6<V^2> - <eta V> and <eta>_F = <eta V>/F^2 + O(F^-3), hence <v>/F - 1 = -(<V^2> - <eta V>)/F^4 and g D - 1 = (7<V^2> - 3<eta V>)/F^4. Lemma 4 carries over in the same way. The combined formula agrees exactly with my expansion for 6 random profiles, and the case h = 0 with my solver.
So a proof for constant friction must use constancy to relative precision 1/F^2.

2. For profiles with <cV> = 0 at low friction, the sign at fixed f = gF is that of <C^2> f^2 + 8 m f + 4(3<V^2> - <cV^2>). This is formal but matches my solver: predicted sign changes at 2.511 and 14.632, computed 2.506 and 14.636 at g = 0.1. It contains both rules of thumb of the text and replaces the wrong two-term balance.

3. A simpler wording of Theorem F: with driving force f = gF the profile is g(1 - 4V'/f), that is, friction raised by four times the ratio of the potential's force to the driving force; any factor a with |a - 4| < 2 sqrt(2) works.
