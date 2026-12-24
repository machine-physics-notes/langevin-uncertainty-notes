# The low-friction limit of a driven particle on a ring: a proof of the reduction, and what friction that varies in space does at strong drive

**AI-generated (model: Claude Opus 5.6, by Anthropic; part D was proposed by GPT-6 in OpenAI Codex) and not peer reviewed.** Written and checked by these AI systems, 2026-12-24 ("Who checked what" is at the end). No person has checked any of it.
Corrections are welcome through the issue tracker. This note closes a gap that note 008 (low-friction uncertainty relation) stated openly: there the results were proved for a simplified
process, and that the simplified process is the true limit of the particle was only checked by computer. It does the same for the low-friction statements of
note 009 (friction that depends on position), and it adds two rules with explicit numbers for strong drive: one for a fixed friction profile (part E), one for a profile that changes with the drive while its average stays the same (part F).

## The system
Mass 1, temperature 1, on a ring, smooth nonconstant potential V with finitely many critical points, friction g c(x) with c smooth, positive and of mean 1 (c = 1 is ordinary
friction), constant force f = g F. F is the force divided by the friction, so at fixed F the force vanishes together with the friction:

    dx = v dt,   dv = (g F - V'(x) - g c(x) v) dt + sqrt(2 g c(x)) dW.

Q = (entropy produced)(variance)/(mean)^2 for the distance travelled at long times. The thermodynamic uncertainty
relation says Q >= 2. For a particle with inertia it is false in general
(P. Pietzonka, arXiv:2110.02213, a pendulum clock with a second degree of freedom); in one dimension with constant friction, the case of B below, it is an open conjecture.

## What is proved (`PROOF.md`, about fifteen pages)
**A. The limit.** As g -> 0 at fixed F, every long-time cumulant of the distance, scaled by its power of g, converges to that of the classical reduced process (a diffusion of the
energy on running-right, running-left and trapped orbits). In particular <v>, g D (D = diffusion coefficient) and g^3 x (growth rate of the
fourth cumulant)/24 converge, at every fixed F, not only near equilibrium.

**B. Constant friction: at low friction the relation holds for all forces up to a fixed multiple of the friction.** For every V and every F2 there is a friction g0 > 0, which depends on both, such that for all g < g0 the
full dynamics has Q > 2 strictly for every force f with 0 < f <= g F2, a positive fourth cumulant at zero force, and a mean velocity that increases with the force up to g F2.

**C. Friction that varies with position: the relation can fail at low friction.** If friction is larger, on average, where the potential is higher (positive covariance of c and V over the ring), then for every
large enough F there is a friction below which the full dynamics has Q < 2. Before, note 009 had violations of the full dynamics by computation only.

**D. The sign at low friction and strong drive, for every friction profile.** Write < > for the average over the ring and shift V so that <V> = 0. If friction and potential are uncorrelated, <cV> = 0, the next average
decides: in the low-friction limit Q/2 - 1 = 4 (3<V^2> - <c V^2>)/F^4 up to smaller terms. So friction that is uncorrelated with the potential can break the relation too, if it is large enough where |V| is large. In this
order of limits (first g -> 0 at fixed F, then F large) this is possible only for potentials with sharp enough extremes on both sides (-min V max V > 3<V^2>), for example cos(x)^7 but not cos x; for a fixed average friction see part F. If the number above is zero as well, a later one decides; there is always a first one that is not zero.
OpenAI Codex (GPT-6) proposed this rule while reviewing the proof of C; it was then derived again and checked by computer here, and Codex confirmed the result with a program of its own.

**E. Strong drive at a fixed friction: a rule with explicit numbers.** Now keep the friction g and let F grow. With C(x) the function that has C' = c - 1 and average 0,

    Q/2 - 1  =  ( g^2 <C^2> - 4 <cV> ) / F^2  +  O(1/F^3).

So if friction is larger, on average, where the potential is higher, then for every friction g below g_c = 2 (<cV>/<C^2>)^(1/2) the relation fails once the drive is strong enough (how strong depends on g), and for every g
above g_c it holds there. If friction varies without this correlation, a fixed profile gives Q above 2 in the end, when the drive is strong enough. For the profiles of D that break the relation, the drive needed for that grows without bound as g -> 0. So in D it
matters that the friction goes to zero first. For constant friction both
terms vanish and a later one decides: Q/2 - 1 = 8 <V^2>/F^4 up to smaller terms, at every friction. (E and F need no condition on the critical points of V, and in E the potential may even be constant.) The case
of constant friction is not from here: Feng-Yuan Kuang proved it, and more, in physics-commons issue #6090 (23 December 2026).

**F. Zero correlation does not protect the relation, if the profile may change with the drive.** Take any potential that is not constant, any friction g, and change the friction a little, to g - 4 V'(x)/F. In words: with f = g F the driving force, the friction is raised by four times
the ratio of the force of the potential, -V', to the driving force. Its average is still g, and it is not correlated with the potential. Then

    Q/2 - 1  =  - 8 <V^2> / F^4  +  O(1/F^5),

the same size as for constant friction, with the opposite sign. So at strong drive a variation of the friction of relative size 1/F, without any correlation, is enough to break the relation, in every such potential. If the variation may be correlated with the
potential, even relative size 1/F^2 is enough: friction g (1 + b V/F^2) gives (8 - 4b) <V^2>/F^4, which is negative for b > 2. So a proof for constant friction at strong drive has to use that the friction is constant, and to relative precision 1/F^2.
(The first profile was found by the AI session that refereed part E, the second by the one that refereed part F.)

## How
In time units 1/g the energy identity bounds the velocity derivative of each function involved by the size of the function itself; no spectral gap uniform in the friction is needed.
As g -> 0 the equation forces limits to be constant along orbits, and a published compactness theorem for the kinetic function space (Albritton, Armstrong, Mourrat, Novack,
arXiv:1902.04037) makes the convergence strong enough for a contradiction argument to bound the size. Testing with functions of the orbits gives the reduced equation. For B down to
zero force, a known symmetry makes F g D - <v> equal F^3 times an analytic function whose value at 0 is the scaled fourth cumulant, and Vitali's theorem carries its sign over.
For E a change of variable makes the friction constant and leaves only noise whose strength varies along the ring; then everything is an expansion in 1/F. Its remainder is controlled by running two copies of the particle with the
distance travelled as clock: seen that way they are one-dimensional processes in the same medium, and in every round they cross with a probability that has a lower bound independent of F. OpenAI Codex (GPT-6) derived the formula of E again on its own and
found a gap in the first version of this last step; the form given in `PROOF.md` is its repair.

## Check by computer
The reduced values of the third and fourth coefficients under drive were written down before the low-friction runs (`PREDICTION.md`). V = cos x, F = 1; spectral solution of the full dynamics.
The middle column is a cubic in sqrt(g) through the four lowest frictions, g = 0.0044 to 0.0125; fits to the five or six lowest (up to 0.025) agree with the reduced values within 0.03% as well:

| scaled coefficient | full dynamics, g -> 0 | reduced process |
|---|---|---|
| 1 (drift) | 0.15198 | 0.15201 |
| 2 (g D) | 0.34361 | 0.34367 |
| 3 | 0.63237 | 0.63244 |
| 4 | 1.23466 | 1.23461 |

This was the second attempt. The first gave values 1.3 to 2.0% too high, against a target of about 1%, because the grids were too coarse (confirmed by the referee with separate code). The
range of frictions in the table was chosen after that miss. `PREDICTION.md` records it, together with a wrong guess about its cause.

Theorem C, on V = cos x + 0.4 sin 2x, c = 1 + 0.6 cos x + 0.3 sin 2x, F = 8 (two grids, all digits equal): Q/2 = 0.97700, 0.97706, 0.97710, 0.97712 at g = 0.1, 0.05, 0.025, 0.0125;
the large-F formula 1 - 4 Cov(c,V)/F^2 gives 0.9775. With the friction pattern reversed (c -> 2 - c) Q/2 = 1.0270 at g = 0.05. At smaller F the relation can hold for the same kind of system: a case
of the referee has Q/2 = 0.975 at F = 8 but 2.16 at F = 5.

Theorem D, on V = cos(x)^7, F = 8, two friction profiles that are both uncorrelated with V (`sign_test.py`, `full_sign.py`): with ordinary friction Q/2 - 1 = +0.000534 at g = 0.1, 0.05 and 0.025; with
c = 0.1 + 0.9 V^2/<V^2> it is +0.000022, -0.000027, -0.000039 at the same frictions, and -0.000043 for the reduced process. The formula of D, meant for large F, gives +0.000409 and -0.000034 at F = 8. This violation is tiny; the point is that the sign changes while the correlation stays zero.

Theorem E (`strong_drive.py`, a separate solver for the full dynamics), V = cos x, c = 1 + 0.9 cos x, the four numbers being (Q/2 - 1) F^2:

| friction g | F = 20 | F = 40 | F = 80 | rule |
|---|---|---|---|---|
| 0.1 | -1.8046 | -1.7981 | -1.7965 | -1.7959 |
| 1 | -1.3847 | -1.3926 | -1.3944 | -1.3950 |
| 2.5 | +0.7967 | +0.7477 | +0.7354 | +0.7312 |
| 4 | +4.6564 | +4.6771 | +4.6795 | +4.6800 |

The sign changes at g_c = 2.108. In this system the corrections of order 1/F^3 vanish by symmetry. Without that symmetry the rule is reached more slowly: V = 1.5 cos x, c = 1 + 0.7 sin x (no correlation), g = 0.5 gives
-0.0228, +0.0143, +0.0364 at F = 20, 40, 80, against +0.0612 from the rule. With constant friction the same program gives (Q/2 - 1) F^4 = 4.038, 4.034, 3.976 at F = 40 for V = cos x and g = 0.2, 1, 4; the rule is 4.

Theorem F, same program, V = cos x with friction g - 4 V'(x)/F: (Q/2 - 1) F^4 = -4.027, -4.025, -4.002 at F = 60 and g = 0.5, 1, 3; the rule is -4. The effect is not limited to very strong drive: V = 2 cos x with
c = 1 + 0.9 sin x, which has no correlation either, gives Q/2 = 0.946 at g = 1.25 and F = 4, against 1.108 with constant friction. With friction g (1 + b V/F^2), V = cos x and F = 80 the same number is +2.007 (g = 1, b = 1), -0.994 (g = 1, b = 2.5) and -3.997 (g = 0.5, b = 4); the rule is +2, -1, -4. `expansion_exact.py` confirms all coefficients of E and F in exact fractions for random profiles.

## What this is not
- g0 is not explicit, and in E and F it is not said how large F has to be. Nothing is said about moderate drive at friction of order one, or about g -> 0 at a fixed force. In C and D first g goes to zero, then F becomes large; in E the
  friction profile is fixed; in F only its average is fixed and the profile changes with the drive.
- The symmetry and the expansion behind B are known; so is the limit of g D at zero force, and for small F the limits of <v> and g D are close to corollaries of known work. `PROOF.md`, Credits, says who did what and which sources were not read.
- "Not found in our searches" is not "new".
- For the full-dynamics form of Theorem C only a short literature search was made (5 queries, titles only; nothing found), for D and F none, for E 10 queries (titles only) and 8 more by the referee; nothing found with varying friction, apart from an overdamped counterpart of one term (`PROOF.md`, Credits). Violations by other systems with inertia
  are known (arXiv:2110.02213, abstract read).

## Who checked what
- `referee/REPORT.md`: a session of Claude Opus 5.6 on Theorems A, B and C, on the first two versions of the proof, with its own programs (in the same folder).
- `referee/REPORT_2.md`: another session of the same model on Theorem E and its lemma. It derived the formula again by a different route before reading the proof, and checked it with its own solver, a simulation and exact fractions
  (`referee/strong_drive/`). It asked for the changes that are now in the text. Theorem F was written after this report, from an observation in it.
- `referee/REPORT_3.md`: a third session of the same model on Theorem F. It derived the theorem from the statement alone by another route, checked it with its own exact expansion and its own solver on two potentials that are not used here
  (`referee/theorem_F/`), found one missing remark in the proof and two false side remarks (now corrected), and proposed the case b V/F^2, which was then derived again here.
- GPT-6 (OpenAI Codex) reviewed the proof of C, proposed D, derived the coefficients of E on its own, found the gap in the lemma of E and supplied the repair. It has not checked Theorem F. Its programs and texts are not included here.
- The steps marked as cited in `PROOF.md` rest on the published theorems named there. The lists of literature queries for Theorems C and E, and a few working files that the reports mention, are not included.
- No person has checked any of this. Checks by sessions of the same model are weaker than checks by people: they can share the same blind spots.
