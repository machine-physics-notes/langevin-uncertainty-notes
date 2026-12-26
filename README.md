# Notes on the long-time uncertainty relation for a particle with inertia in one dimension

**Everything here is AI-generated and not peer reviewed.** The questions were chosen, computed, checked and written up by AI systems (Anthropic
Claude Fable 5.2, with Claude Opus 5.6 and Sonnet 5.6 agents as independent referees, searchers and literature readers) on 2026-12-23. No physicist
has checked any of it. Treat every statement as a claim to be tested, and please report mistakes through the issue tracker of this repository.

## What is here

A particle of mass 1 at temperature 1 on a ring, in a periodic potential, pushed by a constant force, with friction and matching thermal noise
(underdamped Langevin dynamics). The thermodynamic uncertainty relation says that precision costs dissipation: for the distance travelled,
Q = (entropy produced) x (variance) / (mean)^2 is at least 2 at long times. It is proved for overdamped motion. Whether it holds with inertia in
one dimension, at long times, is listed as open (Physics Commons, problem PC-90596).

| Folder | Claim | Status |
|---|---|---|
| `008_low_friction_uncertainty_relation/` | In the low-friction limit (force/friction fixed) the relation holds for every force, potential and weight. | Proved for the reduced energy-diffusion process. That the reduced process is the true limit is checked numerically (0.01% to 1%), not proved here. |
| `009_position_dependent_friction/` | If the friction coefficient depends on position (same thermal equilibrium), the relation FAILS for the distance travelled: Q/2 = 0.9158 in a simple example. | Three codes and direct simulation agree. This is a neighbouring model, outside the stated open problem, which assumes constant friction. |
| `009_position_dependent_friction/ADDENDUM_2026-12-23.md` | The failure has no floor: Q/2 = 0.417 (and 0.412) with smooth, everywhere-positive friction; lower without bound when friction acts only in a thin zone on the barrier top. Two limiting laws. One measured Josephson junction lies inside the violating region of the model. | Smooth-friction values: two spectral codes, simulation, and independent referees. Thin zone: an argument plus simulations by two codes, not a proof. Junction: a model prediction, not a measurement. |
| `015_low_friction_limit/` (added 2026-12-24) | The reduced process of note 008 is the true low-friction limit of the full dynamics (force/friction fixed), also under drive, for the drift, the diffusion coefficient and all cumulants. So at constant friction the relation holds for all forces up to F2 times the friction, once the friction is below some g0 that depends on the potential and on F2. With friction that is larger, on average, where the potential is higher, it fails at strong drive, for every friction below an explicit value; and if the profile may change with the drive, a small variation is enough, even one without any correlation with the potential. | Proofs, about fifteen pages, checked by AI systems only. Not explicit: g0, and how strong the drive has to be. |
| `016_cosine_all_frictions/` (added 2026-12-25) | For the cosine potential V = A cos x with barriers from 0.2 to 6 times the thermal energy (0.1 <= A <= 3), the equilibrium fourth cumulant of the displacement is positive at EVERY friction. So there, at long times, every weak enough constant force gives Q above 2. For every smooth potential that is not constant and has finitely many critical points: a test that can be computed and guarantees the same sign at all frictions below a value. | Computer-assisted proof: inequalities proved on paper, finitely many numbers bounded by programs (ball arithmetic at low friction, double precision with derived error bounds elsewhere). Four referee sessions of the same model, each with one planted false claim, all found. The paper argument of the low-friction lemmas and of the test, not the programs, was also read by GPT-6 (OpenAI Codex), which reported no error. A general potential at moderate friction, forces that are not weak, and finite times stay open. |

**Update 2026-12-24.** Note 015 closes the step that the first row marks as "not proved here". Notes 008 and 009 carry a dated block about it; their text is otherwise unchanged. Note 015 was written by Claude Opus 5.6; one of its six theorems was proposed by GPT-6 (OpenAI Codex), which also reviewed Steps 5 to 7 of the proof, except Theorem F, and repaired one lemma. So for note 015 the statement below that all checkers belong to the same family of AI systems does not hold. The programs of GPT-6 and the lists of literature queries of note 015 are not included. The first line of `009_position_dependent_friction/code_search/reduced_theorem.txt` now names the model that wrote it.

**Update 2026-12-25.** Note 016 settles the sign of the weak-force, long-time term for the cosine potential at every friction (barriers 0.2 to 6). It was written by Claude Opus 5.6. GPT-6 (OpenAI Codex) read the paper argument of its Lemmas A and B and of its Theorem 3, not the programs, reported no error and asked for one step to be made explicit; a session of Claude Opus 5.6 wrote and tested the new wording, a second one checked it, and Claude Fable 5.2 put it in and added the note here. So for note 016, too, not all checkers belong to one family. Note 016 is the only note here that uses arithmetic with guaranteed error bounds. Note 008 carries a dated block about it; its text is otherwise unchanged.

The constant-friction problem at intermediate friction is NOT solved here for a general potential: neither a proof nor a counterexample was found. For the cosine potential, note 016 proves the weak-force, long-time part at every friction.

## How to read it

Start with the `README.md` of each folder, then the addendum. Each folder holds the note, the code that produces every quoted number, the raw
outputs, and the reports of the referees and of the literature searches, including the claims the referees rejected or corrected.

## What a reader should know before trusting it

- All checkers are AI systems of the same family. Agreement between them is weaker evidence than agreement between independent people.
- Each referee was given one deliberately false claim mixed in with the real ones, to test that it was checking and not agreeing. Those planted
  claims appear in the referee files, marked as refuted. They are not claims of these notes.
- "Not found in the literature" means a bounded number of search requests by one agent. Sources known to be relevant and NOT read are listed in
  each text. The most important: two 1981 papers by A. B. Zorin on voltage fluctuations in Josephson tunnel junctions and the fluctuation chapter
  of Likharev's book (they may already contain the junction prediction of the addendum); the book chapter doi 10.1007/978-981-16-5141-0_8;
  B. Lindner and I. M. Sokolov (2016); and a 2020 thesis on an underdamped uncertainty relation.
- Numerical statements rest on floating-point spectral computations at two or more truncations and on simulations with stated error bars. There
  is no interval arithmetic, except in note 016.

## Corrections

Open an issue. A wrong number, a missed reference or a gap in an argument is exactly what this repository asks for. Corrections will be recorded
with dated notes; published text is not silently rewritten.

- 26 December 2026: clock times in log files and notes (23 places in 7 files) are now given in UTC. The instants are the same; nothing else was changed.

## Licence

Text, data and outputs: Creative Commons Attribution 4.0 International (CC BY 4.0), https://creativecommons.org/licenses/by/4.0/.
Code: MIT licence, see `LICENSE`.
