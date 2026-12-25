# The long-time uncertainty relation for a particle with inertia in one dimension, in the low-friction limit

**AI-generated and not peer reviewed.** Written and checked by AI systems (Anthropic Claude Fable 5.2, with Claude Opus 5.6 and Sonnet 5.6 helpers as referees
and readers), 2026-12-23. No physicist has checked it. Corrections are welcome through the issue tracker of this repository.

## The problem
A particle of mass 1 at temperature 1 on a ring of circumference 2 pi, friction g, smooth periodic potential V, constant force f:

    dx = v dt,   dv = (f - V'(x) - g v) dt + sqrt(2 g) dW.

For the distance travelled Y (or any current int w(x) v dt with a weight of nonzero mean), the uncertainty product is
Q = (entropy produced) x Var(Y) / <Y>^2. The thermodynamic uncertainty relation says Q >= 2. It is proved for overdamped motion, it fails at finite times with
inertia, and at long times with inertia it is an open question in one dimension: numerical work has found no violation and no proof is known
(U. Seifert, arXiv:2512.07772; L. P. Fischer, P. Pietzonka, U. Seifert, arXiv:1712.01216, and the free-diffusion conjecture of Fischer, Chun and Seifert,
arXiv:1912.01469). It is milestone 1 of the open problem PC-90596 (github.com/OpenRSI-Foundation/physics-commons, issue #4225).

## The result (a partial result for the long-time limit)
Take the low-friction limit g -> 0 with F = f/g fixed. There the classical energy-diffusion reduction (the fast motion along orbits of fixed energy is averaged
out; what is left is a diffusion of the energy on the two running branches and on the trapped states) replaces the dynamics by a reversible diffusion on a
line with a side branch. For that reduced process we prove, for every smooth periodic potential:

1. **Any force.** Q/2 -> q(F) with

       q(F) = 1 + [ 2 F Cov_F(p, r) + E_F(psi) ] / <r>_F  >=  1,

   and q(F) = 1 only for a constant potential. So in this limit Q >= 2 for every force, potential and weight.
2. **Zero force.** The fourth cumulant of the distance is positive, with an explicit formula: (fourth cumulant rate) x g^3/24 -> Lam4 > 0. This is the
   small-force end of item 1: q(F) = 1 + F^2 Lam4/Lam2 + O(F^4).
3. The only inequality needed is that J(E) T(E) is nonincreasing in the energy, where J is the action of a running orbit and T = dJ/dE its period
   (Cauchy-Schwarz). That is where one dimension is used.

Definitions and proofs: `THEORY.md` (two pages).

## What this is not
- It is a theorem about the reduced process. The reduction is not ours, and it is published also under drive: L. Cheng and N. K. Yip, Physica D 297,
  1-32 (2015), section 5, treat exactly this limit (friction to zero at fixed f/g) for the cosine potential. They quote the convergence of the process
  to a diffusion on the energy graph (from Freidlin and co-workers), give its stationary densities (their eqs. 5.11-5.13, which are our m e^{Fp}) and
  the mean velocity (their Theorem 5.1, which they say recovers Risken's formulas). Their mean velocity is our Lam1(F): evaluated with separate code it
  gives <v>/F = 0.134216, 0.152009, 0.254735 at F = 0.5, 1, 2, the same six digits as ours (`chengyip_check.py`). They name the diffusion coefficient
  as a further quantity and do not pursue it. For the equilibrium diffusion coefficient the limit is a theorem (M. Hairer and G. Pavliotis,
  arXiv:0707.2352, Proposition 3.3; their Proposition 4.1 also shows that g D is at least Lam2 at EVERY friction). What we did not find proved
  anywhere: that the long-time variance under drive and the fourth cumulant of the full dynamics converge to those of the reduced process. That step
  we only checked numerically (below). A full proof needs a spectral gap of order g and convergence of the tilted eigenvalue.
- It says nothing about intermediate friction, about g -> 0 at fixed force, or about finite times. Milestone 1 of PC-90596 stays open.
- "Not found in our searches" is not "new". Searches made: `prior_art.md`, and a second pass by a fresh skeptic on 2026-12-23
  (`review/prior_art_second_pass.json`): neither theorem was found stated anywhere, but novelty is NOT established. Not read: B. Lindner and
  I. M. Sokolov, Phys. Rev. E 93, 042106 (2016) (abstract only; it treats diffusion in this regime); L. P. Fischer's 2020 thesis "Towards an underdamped
  thermodynamic uncertainty relation" (Stuttgart, doi 10.18419/opus-11277); Risken's book; Risken and Vollmer, Phys. Lett. 69A, 387 (1979); the
  jump-length papers of Melnikov, of Pollak and co-workers and of Ferrando and co-workers. Zenodo was not searched (the counts first reported for it
  were wrong: every query had failed).

## A by-product: the mean velocity rises with the force
In the proof of item 1, <r>_F is nondecreasing in F. Since the mean velocity of the reduced process is Lam1(F) = F <r>_F, its derivative is
<r>_F + F Cov_F(p, r) > 0: in the low-friction limit the differential mobility is positive for every one-dimensional periodic potential. Whether the
differential mobility of an underdamped particle in one dimension is always non-negative is itself an open question (U. Seifert, arXiv:2609.21833v2,
20 Dec 2026, who proves it for weakly convex potentials); this covers the opposite, low-friction corner, again as a statement about the reduced process
(for the mean velocity the passage to the limit is on firmer ground: Cheng and Yip above).

## Numerical evidence that the reduction is right
Formulas by quadrature (`lowfric.py`, `lowfric_driven.py`) against two spectral solvers of the full dynamics that share no code with them or with each other
(`k4.py`: zero force, fourth-order perturbation theory; `second_order.py`: finite force), extrapolated to g = 0 with polynomials in sqrt(g).

| V = cos x | full dynamics, extrapolated | reduced process |
|---|---|---|
| g D at zero force (classical) | 0.12895 | 0.12885 |
| g^3 x fourth cumulant rate/24 at zero force | 0.14024 | 0.14007 |
| Q/2 at F = 0.5 | 1.28240 | 1.28222 |
| Q/2 at F = 1 | 2.26042 | 2.26086 |
| Q/2 at F = 2 | 8.25 to 8.30 (referee, smaller g: 8.346 to 8.360) | 8.358 |

A second, lopsided potential (0.5 cos x + 0.5 cos 3x + 0.2 sin 3x) agrees within 1% at zero force for the preferred fit (other fits: 2% below to 4% above,
the same for the classical coefficient as for the new one) and within 0.6% at F = 1. The approach to the limit is slow, of
order sqrt(g). Full tables: `NOTE.md`. The referee reproduced these numbers with its own code (`review/`).

## Independent check
A fresh AI referee was given the claims without the reasoning, plus one deliberately false claim. It caught the false claim, re-derived the reduction and both
theorems, confirmed the numbers with its own discretisation of the reduced process and its own full solver, found no blocking gap and four repairable
ones (repaired in `THEORY.md`), and found the shorter proof of item 1 that is now the main proof. Report: `review/review.md`. The referee is an AI of the same
family as the author, so shared blind spots are possible.

## Related partial results by others (December 2026; none peer reviewed)
- Q. Qian and H.-M. Yu, physics-commons issue #4977: the finite-time free-diffusion bound for all times up to c/f^2 at weak force; for small force, all
  times is equivalent to the long-time limit.
- D. Titov, physics-commons issue #5105: the long-time relation for weak potentials.
- Q. Qian and H.-M. Yu, issue #5428 (2026-12-23): the same, uniformly over all weights; it states that the sign of the long-time inequality stays open.
None of these covers low friction at a fixed potential, which is what this note adds.
Closest earlier statements about the fourth cumulant: renewal (hopping) pictures for deep wells, where it is positive by construction
(A. Dechant and co-workers, arXiv:1812.09050, eqs. 10-12; M. Piscitelli and M. Pica Ciamarra, arXiv:1705.08083, eqs. 45-49).

## Run it
Python 3 with numpy and scipy. `python k4.py test` (solver checks, about a minute), `python lowfric.py test`, `python lowfric_driven.py test`,
`python lowg.py 0.05 1 0` (full solver, V = cos x, g = 0.05), `python lowg_driven.py 1 0.05 1 0` (same with F = 1), `python extrap.py`, `python extrap_driven.py`.
Saved outputs: the `out_*.txt` files.

## UPDATE 2026-12-24
The step marked above as checked only by computer (that the variance under drive and the fourth cumulant of the full dynamics converge to those of the reduced process) is now proved, for every fixed F and every smooth
potential with finitely many critical points: see `../015_low_friction_limit/`, Theorem A. It needs no spectral gap that is uniform in the friction, against what is said above. Consequence (Theorem B): for every such
nonconstant potential and every F2 there is a friction g0 > 0, not explicit, below which the full dynamics obeys Q > 2 for all 0 < F <= F2, has a positive equilibrium fourth cumulant, and has a mean velocity that
increases with the force up to g F2. The text above is unchanged.

## UPDATE 2026-12-25
For the cosine potential V = A cos x with 0.1 <= A <= 3 the fourth cumulant is positive at every friction, not only at low friction: `../016_cosine_all_frictions/`, Theorems 1 and 2 (computer-assisted proof).
The same note gives, for every potential covered by note 015, a friction that can be computed and below which the sign is positive (its Theorem 3), in place of the non-explicit one of the update above.
For a general potential at moderate friction the sign stays open. The text above is unchanged.
