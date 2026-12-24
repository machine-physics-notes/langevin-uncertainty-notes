# Second referee report: strong drive (Theorem E, Step 7 with Lemma 4), the page and the board note

By a session of Claude Opus 5.6 (Anthropic), 2026-12-24, on version 4 of `PROOF.md`. It had not seen the work before. The report is given in its own words; only its layout is ours. Every point has been answered in the present texts
(version 5), except the renaming of letters asked for in point 17, for which a sentence was added. Its programs and derivation are in `strong_drive/`; run them from that folder with the parent of `referee` on the Python path. The file names
`README_DRAFT.md`, `BOARD_NOTE_DRAFT.md` and "main README" mean the page of this note, a planned message to a public problem board, and the front page of this repository.

**Verdict:** publish after fixes.

Theorem E is right: I get its three coefficients by a different route (travel time with position as the clock), exact rational arithmetic reproduces them for random profiles, and my own solver confirms them on a new system below and above g_c. The proof of Step 7, including the repaired Lemma 4, holds; two small omissions can each be closed in at most two lines. One README sentence is false as written: friction that is uncorrelated with the potential can break the relation for cos x too (V = 2 cos x, c = 1 + 0.9 sin x, g = 1.25, F = 4 has Q/2 = 0.946), and it seems to be possible for every nonconstant potential. The board draft claims more covered ground than exists, and the package says it holds referee reports that are missing for Steps 6 and 7. All quoted tables agree with the outputs except one last digit, and I found no private name, path or machine.

## Problems found

**1. must fix** (015_low_friction_limit/README.md, part D, second to last statement; same wording problem in PROOF.md, Step 6 ('Friction that is uncorrelated with V can still break the relation, if the potential allows it'))

> This is possible only for potentials with sharp enough extremes on both sides (-min V max V > 3<V^2>), for example cos(x)^7 but not cos x.

True only for the limit g -> 0 at fixed F followed by large F. For the full dynamics it is false. V = 2 cos x, c = 1 + 0.9 sin x (<cV> = 0), g = 1.25, F = 4: Q/2 = 0.9462484 with my solver and with the author's strong_drive.solve; my direct simulation gives 0.9442 +- 0.0026 and, at half the time step, 0.9443 +- 0.0047. Control with c = 1: 1.10827, simulation 1.1087 +- 0.0038. V = cos x with the same c: Q/2 = 0.96996 at g = 0.875, F = 4 and 0.99856 at g = 0.556, F = 8. The package's own output shows it too: out_strong_drive.txt, V = 1.5 cos x, c = 1 + 0.7 sin x, g = 0.5, F = 20 gives (Q/2 - 1) F^2 = -0.0228. It is even general: for any nonconstant V take c = 1 - 4 V'/(g F), which has mean 1 and <cV> = 0. The orders g^2 <C^2>/F^2, 8 g <VC>/F^3 and 8 <V^2>/F^4 then add up to (16 - 32 + 8) <V^2>/F^4 = -8 <V^2>/F^4. Computed at F = 60 for three potentials and g = 0.5, 1, 3: between -8.055 and -7.993 times <V^2>/F^4.

Proposed: Write: 'In this order of limits (first g -> 0 at fixed F, then F large) this is possible only for potentials with ..., for example cos(x)^7 but not cos x. At a finite friction, uncorrelated friction can break the relation for cos x as well: V = 2 cos x, c = 1 + 0.9 sin x, g = 1.25, F = 4 has Q/2 = 0.946.' In PROOF.md, Step 6, add 'in this order of limits' to the quoted sentence. The remark on c = 1 - 4 V'/(g F) could be added as a numerical observation; I did not write out the uniform remainder for a c that changes with F.

**2. must fix** (BOARD_NOTE_DRAFT.md, item 1, last sentence)

> Together with #5105, #5864 and #6090 this leaves moderate friction at moderate drive.

More is open. (1) Moderate friction at weak drive, for potentials that are not weak: #5105 needs a weak potential, and #4977 says of itself that "the sign of the long-time excess at general small drives remain open". (2) Low friction at forces above g F2, for example g -> 0 at a fixed force: g0 depends on F2 and the threshold of #6090 depends on the friction. PROOF.md, last section, says this itself. (3) High friction with a force that grows: #5864 assumes a bounded force.

Proposed: Write: 'Still open: moderate friction at every force below the threshold of #6090, weak drive included (unless the potential is weak, #5105), and the corners where friction and force go to their limits together, for example g -> 0 at a fixed force, because the constants in these results are not uniform there.'

**3. must fix** (README.md, 'How to read it'; BOARD_NOTE_DRAFT.md, last paragraph ('Proofs, programs, outputs and referee reports are in the linked folder'); 015 README, part D ('Codex confirmed the result with a program of its own'))

> Each folder holds the note, the code that produces every quoted number, the raw outputs, and the reports of the referees and of the literature searches

Not true for the new folder. The only report, referee/REPORT.md, covers versions 1 and 2 of PROOF.md, that is Steps 0 to 5. There is no report on Steps 6 and 7, no program or output of the Codex checks that PROOF.md and the README cite, and no record of the 5 and 10 literature queries for Theorems C and E.

Proposed: Add these files (Codex report and programs, the review that led to version 4, the query lists, this report), or say in both places which of them are not included.

**4. should fix** (PROOF.md, Step 7 (d), first display)

> For every N there are functions chi_0, ..., chi_{N+1} of the same kind and numbers r_0, ..., r_N, all independent of F, with d_x chi_{k+1} + G_0 chi_k = R 1_{k=0} - r_k (k = 0, ..., N), so chi = sum chi_k F^-k solves G chi = R - ...

G chi also contains the term F d_x chi_0. The listed equations do not exclude it, so the 'so' does not follow. The recursion itself is right: I ran it in exact arithmetic with this condition added.

Proposed: Two lines: 'Take chi_0 = alpha_0(z), so d_x chi_0 = 0 (the equation of order F). The case k = 0 then asks for g (alpha_0'' - z alpha_0') = (circle average of R) - r_0, which gives r_0 = <<R>>.'

**5. should fix** (PROOF.md, Step 7 (a) and (d))

> If G phi = V' - <V'>_F, Ito's formula turns the integral of V' - <V'>_F into boundary terms ... / A constant added to phi changes nothing in (2); choose it such that <psi>_F = 0. By Lemma 4 |psi| <= C F^{-N-1} (1 + z^{2p})

It is never said which solution phi is meant or that it grows at most like a polynomial. Both the vanishing of the boundary terms and the use of Lemma 4 for psi = phi - chi (is it the psi of the lemma?) need that.

Proposed: Two lines in (a): 'phi is the function that Lemma 4 gives for R = V' - <V'>_F (up to a constant factor, p = 1). Two solutions of polynomial growth differ by a constant, because P_t f -> <f>_F for every f of polynomial growth.'

**6. should fix** (PROOF.md, Step 6, end of the example)

> If one simply adds the two formulas, they balance at the force gF = (8|d|/<C^2>)^{1/2} = 0.63 in the example (C as in Step 7). That is a rule of thumb and not a theorem, because neither proof covers g -> 0 at a fixed product gF

As a general rule of thumb it misses a term of the same size. The next order of Theorem E is [8 g (<VC> + <C^2 V'>) + 2 g^3 <C^3>]/F^3, and at fixed gF its first part is of order F^-4 like the other two. It vanishes in the example only because V and c are even. Counterexample V = cos x, c = 1 + 0.5 sin x, g = 0.2, F = 20: the two formulas give +3.75e-5, all three terms give -1.25e-5, the full dynamics gives -1.31e-5. So the rule of thumb can have the wrong sign.

Proposed: Add: 'For other profiles the next order of Theorem E, 8 g (<VC> + <C^2 V'>)/F^3, has the same size at fixed gF and must be added; here it is zero because V and c are even.' The coefficients of the next order for <v>/F, g D, Q/2 are -1, 7, 8 times g (<VC> + <C^2 V'>), plus 0, 2, 2 times g^3 <C^3>.

**7. should fix** (015_low_friction_limit/README.md, part E and its table)

> Friction that varies without this correlation always pushes Q above 2 at strong drive once the friction is fixed

Correct as a limit, but the table shows only the system in which the F^-3 term vanishes by symmetry, so the rule looks accurate to 0.2% at F = 40. The same program's uncorrelated system still has the opposite sign at F = 20 and is 40% off at F = 80: -0.0228, +0.0143, +0.0364 at F = 20, 40, 80, rule +0.0612 (g = 0.5). For small g the drive that is needed grows like 1/g, about F > 8 |<VC> + <C^2 V'>|/(g <C^2>) when that bracket is negative.

Proposed: Report this row in the README and add one sentence: without a mirror symmetry the corrections are of order 1/F^3 and, at low friction, the drive needed for the final sign grows like 1/g.

**8. should fix** (PROOF.md, Credits, and the end of the statement of Theorem E)

> That is a result of F.-Y. Kuang (physics-commons issue #6090, 2026-12-23), who proves more; the scheme below, carried two orders further, gives the same two parts

The credit is correct for the result, name and date, but silent on the method. Section 2 of #6090 already proves mixing uniform in the drive for constant friction (weighted Harris argument), which is Lemma 4 for c = 1. Its sections 3 and 4 use the same ladder of solvability conditions on polynomials in z as (d).

Proposed: Add: 'For constant friction the uniform bound of Lemma 4 (with another proof) and an expansion of the same kind as (d) are in sections 2 to 4 of #6090. New here: the variable z = v - F + g C, friction that varies, and the proof with two copies.' You may add that the issue was accepted there on 24 December as AI-checked.

**9. should fix** (BOARD_NOTE_DRAFT.md, item 2)

> For c = 1 both terms vanish and the term of #6090, 8 <V^2>/F^4, decides.

The board note never says that V is shifted to mean zero. Its first formula uses Cov(c, V) and does not need that, but this one is wrong for a V with nonzero mean.

Proposed: Write 8 (<V^2> - <V>^2)/F^4, or add 'V shifted to mean 0'.

**10. should fix** (BOARD_NOTE_DRAFT.md, item 2, last sentence)

> If g -> 0 is taken first, uncorrelated friction profiles can have either sign as well (rule proposed by OpenAI Codex).

Profiles have no sign, and 'as well' has no clear reference. It also suggests that only this order of limits allows it, which is false (first problem).

Proposed: Write: 'Friction that is uncorrelated with the potential can give Q/2 - 1 either sign too: at low friction by a rule proposed by OpenAI Codex, and at finite friction for example V = 2 cos x, c = 1 + 0.9 sin x, g = 1.25, F = 4 with Q/2 = 0.946.'

**11. should fix** (README.md, 'Update 2026-12-24')

> one of its five theorems was proposed by OpenAI Codex (GPT-6), which also reviewed one step of the proof

Out of date and in conflict with PROOF.md, lines 4 to 6: Codex reviewed Step 5, checked Steps 6 and 7, and the present form of Lemma 4 is its proposal.

Proposed: '... which also reviewed Steps 5 to 7 and repaired one lemma.' Adjust the bullet 'All checkers are AI systems of the same family' in the same file ('except for note 015').

**12. should fix** (015_low_friction_limit/README.md, 'How')

> seen that way they are one-dimensional processes in the same medium, and they cross within a time that does not depend on F

Stronger than the proof. In each round they cross only with a probability that has a lower bound independent of F. In my simulation (V = cos x, c = 1 + 0.9 cos x, g = 1, starts at z = -3 and 3) it is 0.101, 0.089, 0.093 at F = 20, 80, 320.

Proposed: '... and in every round they cross with a probability that has a lower bound independent of F.'

**13. should fix** (PROOF.md, Credits, for Theorem E)

> for Theorem E another short one (10 queries on the same two sites, titles only; nothing found)

The flat-potential part has a printed overdamped counterpart: Dan and Jayannavar, arXiv:cond-mat/0207350, eq. (8), gives D/D_0 -> 1 + lambda^2/2 = <c^2> at large force. That is the regime F much smaller than g, while Theorem E needs F much larger than g. The model is also a Josephson junction with a cos phi conductance at high bias, and the relevant older work (Zorin 1981, Likharev's book) is named as unread only in the main README.

Proposed: Cite cond-mat/0207350 with this remark on the two regimes, and repeat the unread junction sources here.

**14. cosmetic** (015 README table, row g = 2.5; PROOF.md, 'Numbers' at the end of Step 7)

> | 2.5 | +0.7967 | +0.7477 | +0.7354 | +0.7313 |

The program prints +0.7312. The exact value is 0.73125, so this is only a rounding tie, but text and output differ.

Proposed: Print 0.73125, or use the program's digits.

**15. cosmetic** (BOARD_NOTE_DRAFT.md)

> Materials, pinned: LINK ... it shows how much a proof has to use that assumption.

LINK is still a placeholder. The note shows that a proof must use constant friction, not how much.

Proposed: Insert the pinned link; write 'it shows that a proof has to use that assumption'.

**16. cosmetic** (PROOF.md, Setting and Theorem E; 015 README, 'The system')

> V smooth on it with finitely many critical points

Theorem E needs no condition on critical points and also covers a constant V, but the general assumptions exclude that case. For V = 0 one has g D = <c>_F exactly and Q/2 = 1 + g^2 <C^2>/F^2 + ...

Proposed: Add to Theorem E: 'no condition on critical points; V may be constant'.

**17. cosmetic** (PROOF.md, Step 7; strong_drive.py; referee/REPORT.md and prior_art.md)

> (c) Lemma 4. Fix p and put W = 1 + z^{2p}. / usage: python strong_drive.py about a minute

W, R, U and C each have a second meaning (function space, resolvent and reflection, max V, constants). The program needs about 4 seconds here. The files README_DRAFT.md, priorart/REPORT.md and requests.tsv are cited but not in the package.

Proposed: Rename the weight and the function R in Lemma 4, correct the run time, and mark the missing files as not included.

## Test statements

The referee was given six statements, some of them false on purpose, and had to judge each. All six verdicts are right.

- S1. "With V = cos x and c = 1 + 0.5 cos x the friction at which the sign changes at strong drive is g_c = 2 sqrt(2)." Judged TRUE. <cV> = 1/4, C = 0.5 sin x, <C^2> = 1/8, so g_c = 2 (2)^(1/2) = 2.828. Own solver at F = 160: (Q/2 - 1) F^2 = -0.154 at g = 2.6, +0.0007 at g = 2 sqrt 2, +0.164 at g = 3.05.
- S2. "If the friction is not constant but uncorrelated with the potential, the relation fails at strong drive at every fixed friction." Judged FALSE. With <cV> = 0 the leading term is g^2 <C^2>/F^2 > 0, so the relation holds at strong enough drive at every fixed friction. V = cos x, c = 1 + 0.5 sin x at F = 320: Q/2 - 1 = +3.7e-8, +1.16e-6, +1.08e-5 at g = 0.2, 1, 3. It can fail at intermediate drive, for example -1.3e-5 at g = 0.2, F = 20, but not in the limit F -> infinity.
- S3. "If friction is larger, on average, where the potential is higher, the particle is, to leading order in 1/F, slower at strong drive than the force divided by the friction." Judged FALSE. <v> = F + <cV>/F, so with positive covariance the particle is faster than force/friction = F. Own numbers for V = cos x, c = 1 + 0.5 cos x: (<v> - F) F = +0.2497 to +0.2499, predicted +0.25. The stored files c_*.txt also show <v>/F = 1.0057.
- S4. "In the proof of Lemma 4 the two copies meet in general at different times." Judged TRUE. In part 3 of a round each copy uses its own distance travelled as clock. They meet at the same distance and the same z, but the elapsed times int F/v_i ds differ. The proof says so, and psi depends on the state only. In my simulation the r.m.s. time difference at the meeting is 0.029, 0.0067, 0.0017 at F = 20, 80, 320.
- S5. "For a flat potential and friction that varies with position the relation holds at every strong enough drive." Judged TRUE. At fixed friction, V = 0 gives <v> = F, phi = 0 and Q/2 = g D = <c>_F = 1 + g^2 <C^2>/F^2 + O(F^-3), which is above 1 for large F when c is not constant. For c = 1 + 0.9 cos x I found Q/2 > 1 at all 15 points tested (g = 0.2, 1, 4; F = 0.5 to 80), with (Q/2 - 1) F^2 = 0.4056 against 0.4050 at g = 1, F = 80. The proof of Theorem E does not need a nonconstant V.
- S6. "For constant friction the first correction to g D = 1 at strong drive is 8 <V^2>/F^4." Judged FALSE. The first correction to g D is 7 <V^2>/F^4. The number 8 belongs to Q/2, because <v>/F = 1 - <V^2>/F^4. Exact arithmetic gives exactly -1, 7, 8 for three random potentials.

## Its own checks

A. DERIVATION BEFORE READING THE PROOF (I saw the first words of each proof line while looking for the end of the statement). Route: position s as the clock and the travel time T(X) = int ds/v in place of the displacement. Let e = 1/F.
- Renewal: <v> = 1/<<1/v>> and 2D = sigma_T^2 <v>^3. In this clock the position is exactly uniform.
- dv = [(gF - V')/v - g c] ds + (2 g c/v)^(1/2) dB. Ito for V/v gives gF T = gX + boundary + int V [gF/v^3 - V'/v^3 - g c/v^2 - 2 g c/v^4] ds + int (V/v^2 - 1)(2 g c/v)^(1/2) dB.
- The mean of the bracket is g e^2 <V(1-c)> = -g e^2 <cV>, so <v>/F = 1 + <cV> e^2. The next term is -g (<VC> + <C^2 V'>) e^3.
- Fluctuations: the e^2 part depends on x only and gives no variance. The part e^3 g V(2c-3) z has the Poisson solution 2 <cV> e^2 z.
- Variance of gF T per length: 2g <<c/v>> - 12 g e^3 <cV>, with <<c/v>> = e (1 + e^2 g^2 <C^2>).
- So sigma_T^2 = 2/(g F^3) [1 + e^2 (g^2 <C^2> - 6 <cV>)], g D = 1 + e^2 (g^2 <C^2> - 3 <cV>), Q/2 = 1 + e^2 (g^2 <C^2> - 4 <cV>). This agrees with Theorem E.

B. OWN SOLVER (Fourier in x, Hermite in u = v - F, not the author's variable; D computed in two ways).
System not in the note: V = exp(sin x) - I0(1), c = exp(0.8 sin(x + 0.6))/I0(0.8); <cV> = 0.353187, <C^2> = 0.278028, g_c = 2.254177.
- g = 1.1271 (0.5 g_c), F = 15, 20, 30, 40, 60, 80: (Q/2 - 1) F^2 = -0.9124, -0.9574, -0.9958, -1.0131, -1.0294, -1.0372. Extrapolated Q/2, v, gD: -1.059562, +0.353187, -0.706375. Rule: the same six digits.
- g = 3.3813 (1.5 g_c), same forces: +2.2367, +2.0942, +1.9682, +1.9116, +1.8592, +1.8345. Extrapolated +1.765938, +0.353187, +2.119125. Rule +1.765936, +0.353187, +2.119124.
- Values stable to 7 digits over five truncations at the larger friction.
- Constant friction, same V, <V^2> = 0.676662, targets 8, 7, -1 times it = 5.4133, 4.7366, -0.6767. Extrapolated 5.4135, 4.7368, -0.6767 at g = 0.7 and 5.4148, 4.7381, -0.6767 at g = 3.

C. EXACT CHECK of (d) and (e) in rational arithmetic, own code. The recursion works as described once d_x chi_0 = 0 is required.
- Order F^-2 is exactly Theorem E in all random cases (profiles with 3 or 4 harmonics).
- Constant friction gives exactly -1, 7, 8 times <V^2> at order F^-4. The F^-5 coefficient was 0 in the one case printed.
- Next order, found by a fit and then exact in 14 of 14 new random cases: Q/2 gets [8 g (<VC> + <C^2 V'>) + 2 g^3 <C^3>]/F^3, g D gets 7 g (...) + 2 g^3 <C^3>, <v>/F gets -g (...). Only the <v> part is also derived by hand.

D. UNCORRELATED FRICTION, V = cos x or 2 cos x, c = 1 + 0.9 sin x: Q/2 = 0.9985628 (V = cos x, g = 0.5556, F = 8), 0.9699626 (V = cos x, g = 0.875, F = 4), 0.9462484 (V = 2 cos x, g = 1.25, F = 4). My solver and the author's agree to all digits on two grids each. Simulation of the last point: 0.9442 +- 0.0026 (dt 0.02) and 0.9443 +- 0.0047 (dt 0.01); control with c = 1: 1.1087 +- 0.0038 against 1.10827.

E. RERUNS. strong_drive.py: every printed number identical except the rounding-noise figures (1e-15 against 2e-15). sign_test.py: output identical. Five runs of full_sign.py and two of full_c.py reproduce the stored values. The balance gF = 0.630 and the sign change at gF = 0.649 are confirmed.

F. LEMMA 4, part 3 simulated: meeting probability 0.101, 0.089, 0.093 (+- 0.002) at F = 20, 80, 320, so it does not fall with F.

My programs are in the work folder of this review (own_solver.py, own_test1.py to own_test4.py, own_exact.py, own_exact2.py, own_window.py, own_window2.py, own_cross.py, own_every_V.py, own_mc.py, own_lemma4.py, own_derivation.txt).

## Earlier work it looked for

EIGHT SEARCHES (topics): (1) uncertainty relation, underdamped, space-dependent friction, long time, tilted potential; (2) underdamped particle in an inhomogeneous medium, diffusion and velocity, large-force expansion; (3) Saikia and Mahato model, diffusion and entropy; (4) multiplicative noise, position-dependent damping, high-velocity expansion; (5) Josephson junction with cos phi conductance, voltage noise at high bias; (6) long-time relation at large drive with position-dependent friction, PC-90596; (7) violation by position-dependent damping in one dimension; (8) strong-driving asymptotics with periodic friction. Neither the formula of Theorem E nor a violation by friction that varies with position (outside this project) was found. That is weak evidence only. Pages were read through a tool that summarises them, not line by line.

CLOSEST RESULTS
- https://github.com/OpenRSI-Foundation/physics-commons/issues/6090 (Feng-Yuan Kuang, 23 December 2026): constant friction only; same coefficients -1, 7, 8, plus finite times and all weights.
- https://arxiv.org/abs/cond-mat/0207350 (Dan, Jayannavar): overdamped, friction periodic in space; for a flat potential eq. (8) gives D/D_0 -> 1 + lambda^2/2 at large force, the counterpart of the g^2 <C^2> term when F is much smaller than g; no inertia, no uncertainty relation.
- https://arxiv.org/abs/0807.2725 (Reenbohn, Mahato): the same inertial model with constant force, but only mean velocity and energies, computed numerically; no diffusion coefficient and no expansion.
- https://arxiv.org/abs/1208.2150 (Latorre, Pavliotis, Kramer): constant friction, expansions around zero force; for large force only a cited remark.
- https://arxiv.org/abs/2202.10696 (Dechant), section VI: general bounds with friction that varies with position; no violation and no strong-drive expansion in the part I read.
- https://arxiv.org/abs/1912.01469 (Fischer, Chun, Seifert): the conjecture, constant friction, numerical support.
- https://arxiv.org/abs/2110.02213 (Pietzonka): violation with a second degree of freedom.
- https://arxiv.org/abs/1702.05070: junction with a cos phi term; its reference list names Zorin 1981 on voltage fluctuations, which I could not open and which may contain a high-bias expansion.

CREDIT TO #6090: name, date, result and 'proves more' are correct (compared with issue_6090_proof.md and the issue page; accepted there on 24 December as AI-checked). It is incomplete on the method: section 2 (mixing uniform in the drive) and sections 3 and 4 (expansion with solvability conditions) are the constant-friction counterparts of Lemma 4 and (d).

FOR THE BOARD NOTE I also opened issues 4977, 5105, 5428, 5864, 6313 and the problem page. They show that weak drive at moderate friction and the joint limits stay open.

## Checked and found sound

Step 7, line by line:
- (a): the change of variable, U, the generator, (1) and (2).
- (b): the moment bound.
- Lemma 4: the choice of r (both generator inequalities follow from (b) with p and 2p); part 1 (Dynkin, factor 4/(p g)); part 2 (time at most 2L/F, failure probability O(1/F)); part 3 (time change, F/v_i between 1/2 and 2, independence of the two noises).
- Change of measure: bounded drift over noise inside the box, second moment bounded independently of F, Cauchy-Schwarz gives the q^2 bound.
- Without drift the two copies are independent martingales. The event is stated for the Brownian motions over the whole range of possible clock values, so the dependence between clock and path does no harm. The lower bound is uniform in F and, by compactness, in the start. The order is reversed inside the box, so they have met.
- Every round, failed or not, ends with |z_i| <= 2r. Optional stopping is justified in all three parts, also with one stopping time per copy and in the distance clock.
- D_F is finite; D_F <= K + (1 - delta) D_F with the probability at least delta after the O(1/F) loss; the last average over X^2 uses (b).
- (d): the recursion, the role of alpha_k, r_0 = <<R>>, the bound of <c psi_z^2> by <psi G psi>, the replacement of phi by chi in (2). Two one-line omissions are reported above.
- (e): every coefficient (chi_1, r_1, chi_2, alpha_2', <c>_F with the two test functions zC and C^2/2).
- The consequences: signs, g_c, the case Cov <= 0, constant friction with -1, 7, 8.

Numbers:
- All tables of the 015 README (limits g -> 0, Theorems C, D, E, constant friction) agree with the stored outputs, apart from the rounding tie 0.7313 / 0.7312.
- The values in Step 6 and at the end of Step 7 agree with the outputs.
- The dated blocks in 008 and 009 agree with Theorems A to E.

Privacy: a text search for names, user paths, mail addresses, machine names and keys found nothing private.

## Not checked

- The proofs of Steps 0 to 6 (only their numbers were rerun) and the cited theorems behind them.
- The standard theorem behind 'forgets its start exponentially fast' at one fixed F was accepted as known.
- Kuang's proof line by line; I compared only his statements and coefficients.
- The order F^-3 terms of g D and Q/2 rest on exact algebra for random profiles, not on a written proof. The statement for every nonconstant V with c = 1 - 4 V'/(g F) rests on adding the orders and on numbers for three potentials.
- Notes 008 and 009 beyond their README files, update blocks and the headline values of the main README; the Josephson junction claims.
- Zorin 1981, Likharev's book and the paywalled chapter were not accessible; the last part of arXiv:2202.10696 was not read. Two PDFs that the page reader stored outside my folder were not opened.
- The numbers of earlier search requests (45, 40, 30, 10, 5) cannot be verified from the package.
- The LICENSE file named in README.md is not in my copy.
