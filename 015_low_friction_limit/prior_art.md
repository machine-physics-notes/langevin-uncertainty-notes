MODEL: Anthropic Claude Opus 5.6 | effort: not stated by caller | knowledge cutoff: October 2026 | tools: get.py (curl), PyMuPDF text, local grep; no WebSearch, no WebFetch, no agents | date 2026-12-24

# Prior art for the low-friction limit result (R1, R2, R3)

Reading depth is marked: [READ] = the cited passage and its surroundings read in the full text; [SCANNED] = full text on disk, only searched by keyword; [TITLE] = title only; [MEMORY] = not opened. "NOT FOUND" means not found in 45 requests, nothing more.

## Verdict per claim

### R1. Convergence of v, gD and all cumulants to the graph diffusion: PARTLY KNOWN
| piece | status | where |
|---|---|---|
| gD, zero tilt | KNOWN, proved | Hairer & Pavliotis arXiv:0707.2352, Theorem 1.1 and Proposition 3.3 (lim gD_g = D*) [READ]. Text: "the above theorem implies that lim gD = D*". Method: Freidlin-Weber weak convergence plus friction-uniform resolvent bounds by Villani commutators (Theorem 1.6, Section 6). No tilt. |
| gD(g,h), zero tilt, WITHOUT a spectral gap | KNOWN (posted, AI, not peer reviewed) | Titov, Physics Commons #2507 (PC-6890), proof.md Section 4, eqs (6)-(7) [READ]. V = B cos x, odd velocity powers. Energy bound sqrt(g)*norm(F_v), then a Hilbert-space duality / density argument and identification of the invariant functions; trace at the separatrix handled. This is the closest thing to the R1 method. Dated 2026-12-17. |
| friction-uniform estimate WITH tilt, small F | KNOWN, proved | Iacobucci, Olla & Stoltz arXiv:1702.03685, Theorems 2 and 3 [READ, statements]: L2 decay rate lambda*min(xi,1/xi), prefactor independent of xi, for forcing |tau| <= delta*min(xi,1). In units F = tau/xi this is every |F| <= delta uniformly as friction -> 0. |
| mean velocity, with tilt | PARTLY | Cheng & Yip, Physica D 297 (2015), Section 5, Theorem 5.1 [READ]. They take V_F "in the under-damped limit described by the diffusion on Gamma": the velocity is computed FROM the limiting graph process, using the finite-time weak convergence of Freidlin et al. I saw no proof that the long-time velocity at friction g converges to it (limits t and g not exchanged). |
| gD with tilt, any F | NOT FOUND | Cheng & Yip do NOT treat it. They list "the diffusion coefficient" among further quantities (p. 20, after Theorem 5.2) and say "we do not pursue these ideas" [READ]. Pavliotis & Vogiannou arXiv:0805.0112, eqs (2.13)-(2.17) give the Poisson formula with a tilt and announce the underdamped tilted case for "a separate publication" [READ]; their low-friction formula, Section 3.1, is formal and untilted. Latorre, Pavliotis & Kramer arXiv:1208.2150 expand in F at fixed friction. |
| all higher cumulants, any F; H1_hyp compactness + contradiction | NOT FOUND | |

Consequence (my inference, not in print): for SMALL F, R1 for v and gD is close to a corollary of Iacobucci-Olla-Stoltz (uniform resolvent) + Hairer-Pavliotis (identification of the limit); analytic perturbation theory would then give the higher cumulants near kappa = 0. The new content is arbitrary fixed F and the gap-free route. The paper should say this and cite both.

### R2. Symmetry and F*gD - v = b(F) F^3, b(0) = fourth cumulant: KNOWN (all ingredients printed)
- Symmetry for exactly this model: Fischer, Pietzonka & Seifert, PRE 97, 022143 (2018), arXiv:1712.01216, eqs (32)-(33): alpha(lambda) = alpha(-lambda - F_ext/T) [READ]. They credit Kurchan, J. Phys. A 31, 3719 (1998) [MEMORY of content; seen in their list].
- Expansion with coefficient: Saryal, Friedman, Segal & Agarwalla arXiv:1907.10767, eqs (5)-(6) [READ]. From the symmetry alone: S0 = 2G1, S1 = G2, T0 = 2R1, 3S2 - 2G3 = R1, hence affinity*var/mean = 2 + affinity^2 R1/(6 G1) + ..., with T0 the equilibrium fourth cumulant. This is b(0) = equilibrium fourth cumulant, for a general current. Translating their symbols is one line. They write it for heat exchange and call it universal.
- Same quadratic excess for charge current: Agarwalla & Segal arXiv:1806.05588, eqs (10)-(13) [READ]. Nonlinear-coefficient relations: Saito & Utsumi, PRB 78, 115429 (2008) [TITLE].
- The third-order statement for exactly this model (any V, also asymmetric): Titov, Physics Commons #5105, proof.md Section 3 "Double vanishing in the drive" [READ]; Qian & Yu, #4977, README section "Cancellation for a tilted potential" [READ]. Both give D - v/F = O(F^2) at fixed friction. Neither names the fourth cumulant. Dated 2026-12-22.
- Not found: the wording "b(F) analytic, b(0) = fourth cumulant" written for the tilted washboard.
- Contradiction in print worth one sentence: Latorre-Pavliotis-Kramer, after eq (25), say D_n = V_{n+1}/beta fails for n = 1, ... . For n = 1 it holds: f1(q,p) = -beta*phi0(q,-p), so their extra term, the integral of p*phi0*f1, is odd in p and vanishes (my check; Qian & Yu do the same cancellation).

### R3. Friction threshold g0(V,F2) for the uncertainty relation, positive kurtosis, positive mobility
- Uncertainty relation for all 0 < F <= F2 at low friction, full dynamics: NOT FOUND. The low-friction statement for the REDUCED process, with the convergence step listed as not proved, is posted in Physics Commons #6313 (account machine-physics-notes, 2026-12-24) [READ], i.e. the project's own earlier note.
- Neighbouring regimes, all proved for the full dynamics on Physics Commons PC-90596 and all posted 2026-12-22/23: weak potential, bounded force (#5105); high friction, bounded force (#5864); large force at fixed friction (#6090); reduction of all times to long times at weak force (#4977, #5428). #5105 states D - v/F >= c*eps^2*F^2. Its potential threshold is at fixed ring length in units sqrt(mT)/g, so it does not cover g -> 0 at fixed V. The low-friction corner is the one still free there. This is an active race.
- The bound as a conjecture (numerics only): Fischer, Chun & Seifert, PRE 102, 012120, arXiv:1912.01469, eqs (31)-(32) [READ].
- Positive equilibrium fourth cumulant of the displacement at low friction, full dynamics: NOT FOUND.
- Positive differential mobility: PARTLY KNOWN. Seifert arXiv:2609.21833v2 (20 Dec 2026; J. Phys. A, doi 10.1088/1751-8121/aecc7d) [READ]: proof at ANY friction if V'' < 1/4 in units with time m/g; otherwise it needs an unproved decay assumption on a kernel. In those units the curvature is m V''/g^2, so g -> 0 at fixed nonconstant V always VIOLATES his condition. R3 therefore covers a corner his proof leaves open. He states that no analytic proof for the underdamped case seems to exist, so he must be cited.
- Seifert arXiv:2512.07772 is a review; Box 3 is on underdamped entropy production [SCANNED]. No low-friction result seen.

## Nearest results of any kind (ranked)
1. Titov, PC-6890 #2507, Section 4: gap-free weak-friction limit at equilibrium.
2. Hairer & Pavliotis 0707.2352: rigorous limit at zero tilt.
3. Iacobucci, Olla & Stoltz 1702.03685: uniform estimates with a small rescaled tilt.
4. Saryal et al. 1907.10767, eq (6): the R2 expansion.
5. Fischer, Pietzonka & Seifert 1712.01216, eq (33): the R2 symmetry.
6. Cheng & Yip 2015, Section 5: tilted low-friction graph diffusion and its velocity.
7. Titov #5105 and Qian & Yu #4977: third-order cancellation; TUR in neighbouring regimes.
8. Seifert 2609.21833: differential mobility.
Also: Dechant arXiv:2202.10696, Sec. VIII.D (tilted sine potential, numerics) [SCANNED]; Vu, Vo, Bao & Saito arXiv:2608.20013 (exact fluctuation-response relations, underdamped) [SCANNED], no low-friction limit seen; Carinci & Luckhaus, J. Stat. Phys. 2013, doi 10.1007/s10955-013-0721-0 (tilted, low noise) [TITLE; described in Cheng & Yip].

## Remark outside the task: an error in REFEREE_BRIEF claim 3
The brief says Theta_3 = b(0) F + O(F^3). The symmetry gives Theta = a0 + a2 (kappa+F/2)^2 + a4 (kappa+F/2)^4 + ..., so Theta_3 = 2 Theta_4(0) F = 2 b(0) F, while F Theta_2 - Theta_1 = Theta_4(0) F^3. Saryal et al. (T0 = 2 R1) agree after the factorials. Claim 3 is off by a factor of 2.

## Important and UNREAD
- L. P. Fischer's thesis, doi 10.18419/opus-11277: the repository served a bot check; not opened and not retried. It may hold low-friction or kurtosis material. A person should open it.
- Lindner & Sokolov, PRE 93, 042106 (2016), "Giant diffusion of underdamped particles in a biased periodic potential": closed, abstract withheld [TITLE]. The likeliest place for gD under drive at low friction (physics level). Read before claiming the reduced formula is new.
- Risken's book ch. 11 and Risken & Vollmer papers (low-friction velocity under tilt) [MEMORY]; Freidlin & Weber 1998/1999 [seen through Hairer-Pavliotis and Cheng-Yip only]; Ishii & Souganidis; Komorowski & Olla; Lelievre & Stoltz (Acta Numerica 2016, Hamiltonian limit); Roussel & Stoltz; Albritton, Armstrong, Mourrat & Novack: not opened. **Added 2026-12-24:** the last of these, arXiv:1902.04037, was opened afterwards; the referee (`referee/REPORT.md`) compared its Propositions 2.2, 3.8 and 6.9 with the way they are used in `PROOF.md`.
- Marchenko and co-workers: arXiv 1307.4269, 2407.18592, 2211.14190 [TITLE].
- Spiechowicz & Luczka, "Diffusion in a biased washboard potential revisited", arXiv:2003.07919 [TITLE].
- arXiv:2611.40263 "Asymptotic Variance and Quantitative CLT for Underdamped Langevin Dynamics on Riemannian Manifolds" [TITLE]: recent, may contain friction scaling of the asymptotic variance.

## Searches and their limits
arXiv API: 6 queries (35 hits on low friction, 9 on Hamiltonian graph averaging, 7 on TUR near equilibrium, 10 on tilted washboard, 55 on hypocoercivity with friction; one for named authors). OpenAlex: 57 works citing Hairer-Pavliotis, 60 citing Fischer-Pietzonka-Seifert (first 50 listed), 15 citing Cheng-Yip; titles only. No title in these announces a tilted low-friction diffusivity theorem. Physics Commons issue search: 7 hits for PC-90596, 15 for underdamped, 42 for friction phrases. GitHub repositories: 1 hit (the project's own) and 0 hits. Zenodo: 2 hits, both unrelated by title. INSPIRE and HAL not queried.

## Requests
45 of 45 used (requests.tsv): 43 with status 200, one 404, one 429. Of no use: #15 status 404 (wrong file name), #31 status 429 (OpenAlex rate limit, not retried, topic covered by arXiv #39), #38 status 200 but a bot-check page, #9 status 200 but a wrong work id (useless), #40 status 200 but no abstract.
