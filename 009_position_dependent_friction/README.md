# Position-dependent friction breaks the long-time uncertainty relation for a particle with inertia in one dimension

**AI-generated and not peer reviewed.** Found, checked and written by AI systems (Anthropic Claude Fable 5.2, with Claude Opus 5.6 agents as searcher, referee
and literature checker), 2026-12-23. No physicist has checked it. Corrections are welcome through the issue tracker of this repository.

**Added 2026-12-23, later the same day: see `ADDENDUM_2026-12-23.md`.** The 8% violation reported below is a corner of the effect. With a smooth,
everywhere-positive friction profile the product reaches Q/2 = 0.417 (two spectral codes and simulation); with friction confined to a thin zone on the
barrier top it has no positive lower bound (0.13 and below by two simulation codes). The addendum also gives two limiting laws and places one measured
Josephson junction inside the violating region of the model. The text below is unchanged.

## Setting
A particle of mass 1 at temperature 1 on a ring of circumference 2 pi, periodic potential V(x), constant force f, and a friction coefficient that depends on
position, g gam(x) with gam > 0, with the matching thermal noise:

    dx = v dt,   dv = (f - V'(x) - g gam(x) v) dt + sqrt(2 g gam(x)) dW.

There is one temperature, and at f = 0 the stationary state is the Boltzmann state for every gam(x). For the distance travelled Y at long times, <Y> = <v> t and
Var Y = 2 D t. The uncertainty product is Q = (entropy produced) x Var(Y)/<Y>^2 = 2 f D/<v>, and the thermodynamic uncertainty relation says Q >= 2.
The relation is a theorem for overdamped motion (position-dependent mobility included). With inertia it is not a theorem. For CONSTANT friction in one
dimension and for the distance travelled it is an open question at long times: numerical work has found no violation and no proof is known (U. Seifert, arXiv:2512.07772; L. P. Fischer,
P. Pietzonka, U. Seifert, arXiv:1712.01216; the free-diffusion conjecture of Fischer, Chun and Seifert, arXiv:1912.01469; open problem PC-90596,
github.com/OpenRSI-Foundation/physics-commons, issue #4225). Known long-time violations use something more: a magnetic field, a second degree of freedom
(P. Pietzonka, arXiv:2110.02213), a time-dependent drive, or a current other than the distance travelled: T. Van Vu, V. T. Vo, R. Bao and K. Saito,
arXiv:2608.20013 (eqs. 19-20), break the relation in one dimension at constant friction and flat potential with a velocity-weighted current. So this note
is NOT the first long-time violation in one dimension; it concerns the distance travelled (in a junction: the voltage), the current of the open problem.

## The result
With position-dependent friction the relation fails for the distance travelled in this one-dimensional, time-independent model.

1. **Driven.** V = cos x, gam = 1 + 0.9 cos x (friction larger where the potential is higher), g = 0.4, f = 1.6:
   <v> = 4.1138793, D = 2.3546432, **Q/2 = 0.9157851**. The same with constant friction (gam = 1): Q/2 = 1.0660903.
   Also Q/2 = 0.9274091 at g = 0.2, f = 1.0 and 0.9435360 at g = 0.8, f = 3.2.
2. **Equilibrium.** V = -0.43 cos x, gam = 1 + 0.9 cos x (friction larger where the potential is lower), g = 1, f = 0: the long-time fourth cumulant of Y is
   negative, kappa4/24 = **lam4 = -0.128216** (D = 1.045807). Since Q/2 = 1 + f^2 lam4/D + O(f^3), this is a violation at weak force. With constant friction
   lam4 = +0.66156 at the same parameters, and no negative value has been found for constant friction in about 140,000 evaluations by us (111,524 of them with the
   code in this package, the rest in two earlier searches; about 3,300 in all were rejected as unresolved by the basis and carry no information).
3. **Low-friction limit** (g -> 0 at fixed F = f/g; the classical energy-diffusion reduction, with the action J(E) replaced by
   J_gam(E) = int gam(x) sqrt(2(E - V(x))) dx).
   - At zero force the limit of g^3 lam4 is non-negative for EVERY potential and EVERY gam(x) >= 0 (two short proofs, below). So the negative sign in item 2
     needs finite friction.
   - Under drive, the limit q(F) of Q/2 obeys q(F) = 1 - 4 Cov_x(gam, V)/F^2 + ... at large F (gam normalised to mean 1, covariance over the uniform
     measure on the ring): below 1 whenever friction is larger where the potential is higher. For V = cos x, gam = 1 + 0.9 cos x: q(12) = 0.987333,
     q(20) = 0.995478, and the minimum over F is 0.95142 at F = 6.0.

4. **Weak coupling: exact at second order, and negative at every friction.** For V = A cos x and gam = 1 + b cos x at zero force,

       lam4 = a A^2 + c A b + d b^2 + (fourth order),   a = J2/g^7,   c = 2 J1/g^5,   d = J0/(2 g^3),
       J_n = int_0^inf y^n W(y) dy,   W(y) = exp(-(y - 1 + e^-y)/g^2),

   (W(g t) is the correlation function <exp(i(x(t) - x(0)))> of the free particle.) There are no terms of odd order. Because log W is strictly concave,
   2 J1^2 > J0 J2, so **c^2 > 4 a d at every friction g > 0**: the quadratic form is indefinite, and lam4 < 0 for arbitrarily weak potential and
   arbitrarily weak modulation whenever A/b lies strictly between g^2 (-J1 -+ sqrt(J1^2 - J0 J2/2))/J2. Both ends are negative: friction must be larger
   where the potential is LOWER. At g = 1 the window is -0.596639 < A/b < -0.297199 and the minimum of lam4/b^2 is -0.1086092. For large g the window is
   -1/2 +- 1/(2 g^2) to leading order (it closes on the weak-coupling form of gam e^{2V} = const); for small g its ends are -1.1675 g and -0.4283 g.
   With constant friction (b = 0) only a A^2 remains and a > 0: for every weak potential and every friction lam4 > 0 at leading order, harmonic by harmonic
   (harmonic n has the coefficients of the first harmonic at friction g/n, divided by n^3; two harmonics do not mix at second order).
   The same order gives D = 1/g - J0 A^2/(2 g^3) - A b/(2 g) + (fourth order).
   Limits of this statement: the size up to which the second order decides the sign depends on g. It shrinks at low friction (the ratio of the A^4 to the
   A^2 coefficient is -1.7, -9.4, -21 at g = 1, 0.2, 0.1) and at high friction, where the negative values are also tiny (minimum of lam4/b^2:
   -4.3e-4 at g = 4, -4.7e-7 at g = 16) and the fourth-order terms take over once the size exceeds about 0.5/g^2. The low-friction statement of item 3
   (fixed A and b, g -> 0) is not contradicted: the window moves to A/b -> 0.
   Under drive, Q/2 - 1 is likewise a quadratic form in (A, b) at weak coupling (numbers only, one code, `code_main_checks/out_weak_coupling_driven.txt`):
   at g = 1 it is indefinite for f up to about 0.3 (the equilibrium window) and again at f = 4 and 10 (now for A/b > 0, the sign of item 1), but not at
   f = 0.5 or 1.

## What this does and does not say
- It does NOT refute the constant-friction conjectures cited above: they are stated for constant friction. It shows that a proof of them at finite friction
  must use that the friction is constant, and that the one-dimensional relation is not robust against a natural generalisation of the model.
- It contradicts no theorem. Q >= 2 was never proved for motion with inertia.
- The violation disappears towards the overdamped limit, as it must (`out_overdamped_control.txt`: at f = 1.6, V = cos x, gam = 1 + 0.9 cos x,
  Q/2 = 0.916, 2.188, 2.361, 2.120, 2.017, 1.987, 1.979 at g = 0.4, 1, 2, 4, 8, 16, 32).
- The modulation of the friction alone does not do it: with V = 0, Q/2 = 1.0091027 at the parameters of item 1, and Q/2 > 1 at all 160 points of a scan.
- Item 2 is a bounded window, not a single point: at g = 1 it is negative for potential amplitudes of about 0.3 to 0.55, and it also occurs at g = 0.3, 0.5, 2
  and at modulations 0.3 and 0.6. It sits next to the family gam e^{2V} = const, on which the fourth cumulant of the OVERDAMPED model vanishes.

## Where the model occurs
The model is not ours. W. L. Reenbohn and M. C. Mahato, arXiv:0807.2725, computed the mean current of exactly this particle (sinusoidal potential, friction
varying periodically with a phase shift, constant force). It is also the resistively shunted model of a Josephson junction whose conductance has a
"cos phi" term, G (1 + eps cos phi), with matching thermal noise (F. Sheldon, S. Peotta, M. Di Ventra, arXiv:1702.05070, eqs. 7 and 13). With the junction
potential -cos phi, eps < 0 puts more friction where the potential is higher, which is the sign of item 1 (our example is eps = -0.9 after shifting x by pi);
eps > 0 is the sign of item 2. That paper reports that experiments find eps near -1 while BCS theory predicts eps > 0. We have NOT examined whether the classical
thermal model with these parameter values describes any real junction.

Translation into junction quantities (plain unit conversion by the main AI, not checked by the referees). With capacitance C, mean conductance G, critical current I_c, Josephson energy E_J = hbar I_c/2e and bias current I, the particle has mass
C (hbar/2e)^2, friction rate G/C and force hbar I/2e, so in the units used here: potential amplitude = E_J/kT, f = (I/I_c)(E_J/kT), and
g = sqrt(E_J/kT)/Q_J with Q_J = (plasma frequency) C/G the quality factor. Item 1 is E_J = kT, I = 1.6 I_c, Q_J = 2.5, eps = -0.9. Item 2 is E_J = 0.43 kT,
no bias, Q_J = 0.66, eps = +0.9. Since the voltage is (hbar/2e) times the phase velocity, the uncertainty relation Q >= 2 reads

    S_V(0) >= 4 kT (V/I),

where V is the mean voltage and S_V(0) the low-frequency (one-sided) voltage noise: the noise is at least the Johnson noise of a resistor equal to the static
resistance V/I, with equality for a plain resistor. Q/2 is the ratio of the two sides, so item 1 is a low-frequency voltage noise 8.4% below that level.
The link between the phase diffusion of a current-biased junction and the uncertainty relation is NOT ours: D. Scheer, J. Voeller and F. Hassler, SciPost
Phys. 17, 140 (2024), eqs. 1-2, use it for the overdamped junction, note that the relation can fail with inertia, and report a violation for a junction
coupled to a resonator (a second degree of freedom). A search of 30 requests did not find the inequality written as S_V(0) >= 4 kT V/I. Consistency check
with a known formula: for the overdamped junction above the critical current at weak thermal noise, S_V = (4kT/R) R_d^2 [1 + (I_c/I)^2/2] with R_d the
dynamic resistance (J. Clarke, report LBL-26444, 1988, eq. 2.10, who cites Likharev and Semenov 1972 and Vystavkin et al. 1974). With i = I/I_c this is
S_V/(4kT) = R (i^2 + 1/2)/(i^2 - 1) > R > V/I, so it obeys the bound, as the overdamped theorem requires.

## How it was checked
- Three spectral codes for the full dynamics, by two AI agents that did not see each other's work: `code_search/solver1.py` (zero force, fourth-order
  perturbation theory), `code_search/solver2.py` with `drive.py` (finite force), `code_referee/spec.py`. They agree to 9 digits on item 1 and 7 digits on
  item 2; every number is converged in both truncations (`code_search/c_confirm.json`, `c_confirm2.json`, `code_referee/run1.txt`, `run2.txt`).
- Direct Langevin simulations by both agents. Item 1: 0.9175 +- 0.0012 and 0.9174 +- 0.0012 at two time steps (referee), 0.902 +- 0.007 and 0.924 +- 0.010
  (searcher). Item 2: -0.115 +- 0.011 and -0.136 +- 0.011 (referee), each more than 10 standard errors below zero; -0.167 +- 0.009 and -0.178 +- 0.009
  (searcher, over the window t = 6 to 14, where the exact finite-time value is -0.164). Controls with constant friction and with no potential come out positive
  or zero as they should (`code_search/mc.json`, `mc4.json`, `finite_time.json`, `code_referee/lang.txt`).
- Thermodynamic consistency (referee): Boltzmann state at f = 0 to 1e-16; heat rate g <gam (v^2 - 1)> = f <v>; the generating function of Y obeys the
  fluctuation symmetry theta(k) = theta(-f - k) to 1e-8; no Ito/Stratonovich ambiguity, because the noise amplitude depends on x only.
- The referee was given the claims without the reasoning or the code, plus one deliberately false claim (S4 in `code_referee/verdicts.json`: that the
  modulation alone, without a potential, gives Q/2 = 0.9531). It refuted that one (the value is 1.0091027) and confirmed the others, correcting one digit
  (q(12) is 0.987333; the first value, 0.98737, was a finite-friction number).
- Low-friction statements: reduction derived separately by both agents; q(F) computed by both (`code_search/c_red_driven.json`, `code_referee/run3.txt`);
  two different proofs of the zero-force sign (`code_search/reduced_theorem.txt`, by monotone likelihood ratio; and in `code_referee/verdicts.json`, claim S6,
  by Chebyshev's inequality). The second proof has not been checked by anyone but its author.
- Item 4: found numerically by the main AI with the referee's solver (`code_main_checks/weak_coupling*.py`), then given, without method, to a second fresh
  referee together with one deliberately false claim (W4 in `code_weak_coupling/verdicts.json`: that the window tends to fixed ratios as g -> 0). It refuted
  that one, derived the closed forms by perturbation theory around the free particle and proved the statements above (`code_weak_coupling/proofs.txt`).
  The closed forms agree with the full solver to 3e-9 or better at ten frictions from 0.05 to 16 (`code_main_checks/out_closed_form_check.txt`), with the
  referee's separate matrix perturbation code, and with its full solver at finite size (lam4/b^2 = -0.108613 at g = 1, b = 0.01). The main AI read the
  proofs of the signs, of c^2 > 4ad and of the two limits; the derivation of the closed forms was checked only through these numbers, and the analyticity
  argument (that the expansion has a nonzero radius) has not been read by a second checker.
- All checkers are AI systems of one family, so shared blind spots are possible.

## Prior art ("not found" is not "new")
A literature check of 40 requests (`prior_art/verdicts.json`, `prior_art/searches.txt`; it also carried one planted false claim, G2, which it caught) found no
report of items 1 to 3. Item 4 and the junction form were checked afterwards in a second search of 30 requests
(`prior_art_weak_coupling/verdicts.json`, `searches.txt`; planted false claim K3 caught). It did not find the fourth-cumulant expansion of item 4, with or
without position-dependent friction, but this is weak evidence: two index searches only, and arXiv's own search was unavailable. The companion expansion of
D for CONSTANT friction is old: Aslangul, Pottier and Saint-James, J. Physique 48, 1093 (1987), secs. 3 and 4.5, give the mobility to second order in the
potential at arbitrary friction with its classical limit and credit Fisher and Zwerger (1985). Only the text layer of that scan was read (its equations
are images), so the formulas were compared through their two limiting temperature laws, not symbol by symbol. The closest long-time fourth-cumulant
statement found is A. Piscitelli and M. Pica Ciamarra, arXiv:1705.08083, eqs. 45-50 (constant friction, independent flights, no weak-potential expansion).
Closest work for items 1 to 3: Reenbohn and Mahato (above; mean current only); S. Saikia and M. C. Mahato, arXiv:0807.4395 (same friction, square-wave
drive, diffusion measured); D. Dan and A. M. Jayannavar, arXiv:cond-mat/0207350 (overdamped case, current and diffusion); A. Dechant, arXiv:2202.10696,
section VI, who extends his bounds for motion with inertia to coordinate-dependent friction and leaves open whether his bound can then be tighter than the
overdamped relation (a different question, in the opposite direction).
Not read: T. Iawphniaw, S. Dey, S. Saikia, book chapter, doi 10.1007/978-981-16-5141-0_8 (2021, paywalled; by its title it treats current and diffusion in an
underdamped inhomogeneous periodic system); other paywalled papers of the same group; the older literature on noise in junctions with a cos phi term; Fisher and Zwerger, Phys. Rev. B 32, 6190 (1985); "Systematic perturbation solution
for Brownian motion in a biased periodic potential field", Phys. Rev. E 52, 109 (1995); Risken's book; Likharev and Semenov 1972 and Vystavkin et al. 1974
(quoted here through Clarke); the rest of the list in `prior_art_weak_coupling/verdicts.json`.

## Run it
Python 3 with numpy and scipy (numba for the simulations). Run each script from inside its own folder.
`code_search`: `python validate1.py` (solver checks, seconds), `python c_confirm.py` (item 1 and controls), `python c_confirm2.py` (item 2),
`python c_red_driven.py` (low-friction q(F)), `python mc.py`, `python mc4.py` (simulations, minutes).
`code_referee`: `python run1.py`, `python run2.py` (items 1, 2 and consistency checks), `python run3.py` (low friction), `python lang.py` (simulations).
`code_weak_coupling`: `python closed.py` (closed forms, seconds), `python series.py` (matrix perturbation theory).
`code_main_checks`: `python weak_coupling.py`, `weak_coupling2.py`, `weak_coupling3.py` (minutes), `python closed_form_check.py`,
`python weak_coupling_driven.py`, `weak_coupling_driven_smallf.py`.
Top folder: `python overdamped_control.py`. Saved outputs are the `.json` and `.txt` files next to each script.

## UPDATE 2026-12-24
The low-friction statements of item 3 now hold for the full dynamics, for smooth potentials with finitely many critical points and smooth friction that is positive everywhere (`../015_low_friction_limit/`, Theorems A and C):
if the covariance of friction and potential over the ring is positive, then for every large enough F the full dynamics violates Q >= 2 at low enough friction. Theorem D of the same note gives the sign in this order of limits
(first g -> 0 at fixed F, then F large) for every friction profile, also when the covariance is zero. At a fixed friction the rule is another one (Theorem E): with friction g c(x), C' = c - 1 and <C> = 0, strong drive gives
Q < 2 if g^2 <C^2> < 4 Cov(c,V) and Q > 2 if it is larger. With zero covariance a fixed profile gives Q > 2 at strong enough drive. But if the profile
may change with the drive while its average stays g, zero covariance is no protection either (Theorem F): for every potential that is not constant, the friction g - 4 V'(x)/F gives Q < 2 at strong drive. The text above is unchanged.
