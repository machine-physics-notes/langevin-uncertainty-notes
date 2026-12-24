MODEL: Anthropic Claude Sonnet 5.6 (claude-sonnet-5-6) | extended thinking: on, reasoning_effort 1.5 as shown in the session | knowledge cutoff: October 2026 | tools: Bash (curl, Python, PyMuPDF), Read/Write/Grep/Glob, ToolSearch, WebFetch (loaded, not used), WebSearch

# Prior art: long-time fourth cumulant and TUR, 1D underdamped particle in a periodic potential (searched 2026-12-23)

Units below: T = 1 unless stated. kappa_n = long-time n-th cumulant of X(t) divided by t. D = kappa2/2. j = kappa1.

## Bottom line

**Link between Q1 and Q3 (my two-line derivation, not quoted from a source).** The fluctuation symmetry alpha(lambda,f) = alpha(-lambda-f,f) gives D(f) - j(f)/f = kappa4(0) f^2/24 + O(f^4). So at small drive the long-time TUR (D >= j/f) holds to its first non-trivial order iff equilibrium kappa4 >= 0 (strict sign decides; kappa4 = 0 needs the next order). The same statement for heat currents is in Ptaszynski arXiv:2204.08421, eq. 84, p. 10.

**Q1 (sign of kappa4): PARTLY FOUND.**
- Weak potential, any fixed friction: **positive**, from D. Titov (GitHub, physics-commons #5105, 2026-12-22, AI-written, marked "AI-checked", no expert review). Theorem: D - j/f >= c eps^2 f^2 for potential eps*U, small eps, 0 < |f| <= M. With the line above this gives kappa4(0) >= 24 c eps^2 > 0 (that last step is mine). Smallness of eps is not uniform in friction. I read the statement and part of the proof; I did not check the proof.
- Deep wells, low to moderate damping, model level: Dechant, Kindermann, Widera, Lutz arXiv:1812.09050, eqs. 10-12 (CTRW with Melnikov jump lengths): fourth cumulant = t<l^4>/tau0 > 0. Positivity is built into the renewal approximation; it is not a proof for Langevin dynamics.
- General potential and friction: **not found**, neither a non-negativity statement nor a negative example. Q. Qian and H.-M. Yu (physics-commons #4977, 2026-12-22) write that the sign of the long-time excess at general small drive remains open.

**Q2 (low-friction kappa4 / generating function from energy diffusion): NOT FOUND** (not evidence that it is new).
- No source seen gives kappa4 or the cumulant generating function in the energy-diffusion (action-averaged) limit.
- Nearest: (a) 1812.09050, deep-barrier hopping cumulants; (b) Fischer-Pietzonka-Seifert 1712.01216, eqs. 53-58, p. 8-9: upper bound on the large-deviation function that becomes quadratic as m -> infinity (a bound, not the cumulant); (c) Titov #2507: iterated low-friction limit with energy moments, for variances of odd velocity powers only (seen through the issue and review #2513, not the proof file).

**Q3 (long-time TUR in 1D, no magnetic field): OPEN in general, as far as found.**
- U. Seifert, arXiv:2512.07772 (Dec 2025), p. 3: in one dimension numerics indicate the long-time TUR holds; no proof has been found.
- Fischer-Pietzonka-Seifert (2018), Sec. VII, p. 9: open; no violation seen numerically; linear response holds by the fluctuation relation (for one current this is the leading-order equality, so it does not decide the sign of kappa4). Their proved bound is weaker (eqs. 62-63).
- Fischer-Chun-Seifert 1912.01469: conjecture (eq. 32), numerics only.
- Disproofs are **not** 1D: Pietzonka 2110.02213 needs two degrees of freedom and says the free-diffusion bound holds for most generic landscapes. Violations at FINITE time in 1D exist and are expected (Van Vu-Hasegawa 1901.05715, p. 5, tilted periodic potential).
- Weak driving: proven only for weak potentials (Titov #5105, above; AI, unrefereed). #4977 proves all times 0 < tau <= c/f^2 at small drive and reduces the rest to the long-time sign.
- Low friction: **no proof found** for the first-order current. Titov #2507 disproves the higher odd-power version (v^3, v^5, ...) at low friction; it says nothing against n = 1.
- The problem is listed as open: physics-commons #4225 = PC-90596 (2026-12-20), long-time n = 1 case is its milestone 1.

**physics-commons issue #419 (asked for):** it is NOT about this system. "[PC-90010] Solution: equilibrium fourth-cumulant test and a unique low-energy noise crossover at V/T = 3.00846357..." (closed 2026-12-09, accepted AI-checked). It concerns the coherent-transport TUR in the Kondo crossover: equilibrium C4/C2 < -1/2 would imply a violation. No particle, no periodic potential, no underdamped dynamics.


## Sources

"full" = text extracted; I read the listed passages and keyword-grepped the rest, not cover to cover. PDFs and .txt are in `papers\`.

| Source (URL) | Opened | Closest statement (my words), place | Answers |
|---|---|---|---|
| https://arxiv.org/abs/1712.01216 Fischer, Pietzonka, Seifert, PRE 97, 022143 | full, sections III-VIII | 1D ring; TUR open, no numerical violation, p.9; large-mass LDF bound eq.58 p.9 | Q3 (open), Q2 (bound only) |
| https://arxiv.org/abs/1912.01469 Fischer, Chun, Seifert, PRE 102, 012120 | full, passages | free-diffusion bound conjectured for 1D, eqs.32-33, numerics only, p.5-9 | Q3 |
| https://arxiv.org/abs/2110.02213 Pietzonka, PRL 128, 130606 | full, passages | violation with escapement + oscillator (2 d.o.f.), p.1-5; the (finite-time) bound holds for most generic potentials, p.4 | Q3 |
| https://arxiv.org/abs/2204.08421 Ptaszynski, PRE 106, 024119 | full, passages | near equilibrium, TUR violation equals negative skewness/kurtosis, eq.84 p.10; Markov networks near equilibrium non-negative, p.12; nothing 1D underdamped seen | link for Q1 |
| https://arxiv.org/abs/2512.07772 Seifert, review | passage | 1D long-time TUR indicated numerically, unproven, p.3 | Q3 |
| https://github.com/OpenRSI-Foundation/physics-commons/issues/4225 | body + comments | open problem statement, n = 1 | Q3 |
| https://github.com/OpenRSI-Foundation/physics-commons/issues/5105 + https://github.com/DTitovAI/physics-commons-research/tree/448b904df28962b2838c484f17e35d47a9c23c9d/pc-90596-weak-potential | issue, review.md, proof.md sections 1-2 and greps | weak-potential gap D - j/f >= c eps^2 f^2 | Q1, Q3 (partial) |
| https://github.com/OpenRSI-Foundation/physics-commons/issues/4977 + https://github.com/QingyunQian/OpenProblemHunter/tree/24bc9340e2ef84f1819690bbad2bfe3cbc2969c1/problems/PC-090596-kinetic-uncertainty | issue + README full | Var_0 >= D K(t) + delta(1-e^-t)^2; D(f)-M(f) = O(f^2); long-time sign open | Q3 (partial), Q1 (says open) |
| https://github.com/OpenRSI-Foundation/physics-commons/issues/2507 and /2513 | issue excerpts, keyword lines | n >= 3 counterexamples, low-friction limit; NOT SEEN: any kappa4 | Q3 (n >= 3 only) |
| https://github.com/OpenRSI-Foundation/physics-commons/issues/419 | body + comments | Kondo TUR, unrelated | none |
| https://arxiv.org/abs/1812.09050 Dechant et al. | full, passages p.1-4 | CTRW kurtosis positive, eqs.10-12 | Q1/Q2 (deep-well model) |
| https://arxiv.org/abs/1705.08083 Piscitelli, Pica Ciamarra | passages | underdamped non-Gaussian parameter decays as renewal k/(Gamma t), eq.49 (Il'in-Khasminskii and Brownian); numerics of long-time decay; no sign theorem seen | Q1 context |
| https://arxiv.org/abs/2202.10696 Dechant | passages | underdamped bounds with extra terms; numerics: ordinary TUR holds long-time in a periodic potential, p.19 | Q3 |
| https://arxiv.org/abs/1901.05715 Van Vu, Hasegawa | passages | finite-time violation for displacement in tilted periodic potential, p.5 | Q3 (finite time) |
| https://arxiv.org/abs/1907.06221, /2106.01599, /2203.05512 | greps | generalized underdamped TURs with extra terms; not the plain bound | none |
| https://arxiv.org/abs/0805.0112 Pavliotis, Vogiannou | grep | low-friction D; NOT SEEN: fourth cumulant | none |
| https://arxiv.org/abs/2211.14190, /1307.4269, /2003.07919 | grep | diffusion coefficient; NOT SEEN: kappa4 | none |
| https://arxiv.org/abs/2608.12421 Rusch, Franosch | grep | skewness, non-Gaussian parameter for OVERDAMPED tilted cosine | none |
| https://arxiv.org/abs/2501.13875 | first page | kurtosis changes sign, but time-periodically DRIVEN and transient | none |
| https://arxiv.org/abs/2608.20013, /2511.22079, /2405.12305, /2610.34112, /2403.00048, /2508.12936, /2609.04957, /1905.08854 | greps / short passages | entropy-production bounds, other systems; NOT SEEN: 1D proof or kappa4 | none |

## Searches

**Citing papers.**
- OpenAlex: search calls returned 429; after that the shared keyless daily budget was used up, so **no OpenAlex citation list was obtained** (only the count for FPS: 62). No API key was created.
- Semantic Scholar citations: FPS 41, FCS 29, Pietzonka 57, Ptaszynski 3; 111 unique, 100 with abstracts. All titles read; abstracts keyword-screened (underdamped / inertia / washboard: 21 hits). List: `papers\citing_papers_semanticscholar.txt`.
- OpenCitations: FPS 49, FCS 25, Pietzonka 51, Ptaszynski 6 citing records; 104 unique DOIs plus 16 without DOI; titles read, 40 Crossref abstracts screened.
- None of the lists showed a 1D proof or disproof. FPS count 62 (OpenAlex) vs 41/49 elsewhere: some citers may be missed.

**arXiv API (hits).**
- "super-Burnett" + "periodic potential" 0; + Langevin 0; + Brownian 0
- "non-Gaussian parameter" + underdamped + "periodic potential" 0; without underdamped 2
- kurtosis + underdamped + "periodic potential" 0; kurtosis + "periodic potential" + Langevin 0
- "fourth cumulant" + Langevin + periodic 0; "fourth cumulant" + "periodic potential" 0
- "large deviation" + underdamped + "periodic potential" 1 (FPS); "large deviations" + Kramers + "periodic potential" 1
- "energy diffusion" + cumulant + "low friction" 0; "low friction" + cumulants + "periodic potential" 0; "small friction" + "large deviations" + Langevin 0
- "thermodynamic uncertainty" + underdamped + "one dimension" 1; + proof 0; + "periodic potential" 3; same phrase + underdamped, 2024-2026: 8
- "free diffusion" + "uncertainty relation" + underdamped 4
- "nonlinear mobility" + periodic + underdamped 0; "Burnett coefficient" + "periodic potential" 0; skewness + "linear response" + "periodic potential" 0
- cumulants + "low friction" + Brownian 0; "large deviations" + "small friction" + periodic 0; "large deviations" + underdamped + averaging + energy 1
- "full counting statistics" + underdamped + washboard 0; "higher cumulants" + "periodic potential" + diffusion 0; "non-Gaussianity" + underdamped + periodic 5; "excess kurtosis" + "periodic potential" 1; kurtosis + washboard 0; cumulants + washboard 0

**GitHub issues / repositories** (`papers\github_zenodo_search.txt`).
- underdamped uncertainty relation one dimension 11 / 0; underdamped "thermodynamic uncertainty" kurtosis 0 / 0; equilibrium kurtosis underdamped 1 / 0; "free diffusion bound" 24 / 0; underdamped "fourth cumulant" 1 / 0; Kramers periodic potential kurtosis 0; super-Burnett underdamped: see file.
- Inside physics-commons: underdamped 7; kurtosis 12; "fourth cumulant" 7; PC-6890 6; PC-90596 3; washboard 0; "periodic potential" underdamped 2.

**Zenodo** (hits): underdamped AND "uncertainty relation" 1 (unrelated title); underdamped AND kurtosis 0; "free diffusion bound" 0; underdamped AND "fourth cumulant" 0; underdamped AND cumulant AND periodic 0; "thermodynamic uncertainty" AND underdamped AND "one dimension" 0; "super-Burnett" 0.

**Web search** (7 queries, no hit count given): fourth cumulant / low friction / super-Burnett; underdamped 1D TUR proof or counterexample 2026; weak-friction large deviations; kurtosis / Burnett surface diffusion; Melnikov / Pollak hopping moments; kurtosis TUR github 2026. Nothing beyond the sources above answered Q1-Q3.

## Could not check

- OpenAlex citation lists (budget). Re-run after the daily reset.
- Risken, The Fokker-Planck Equation, ch. 11; books generally. NOT SEEN.
- Jump-length literature (Melnikov; Pollak, Bader, Berne, Talkner PRL 1993; Ferrando-Spadacini-Tommei): titles/snippets only. These give hop distributions from which deep-barrier kappa4 follows; NOT SEEN whether any writes kappa4.
- Lacasta/Sancho 2004, Hairer-Pavliotis 2008, Spiechowicz's low-friction papers beyond those listed: not opened.
- Macieszczak et al. 2018 (linear-response TUR); Fischer's thesis; Z. He's removed Zenodo record.
- Code and Lean files in the Titov and Qian repositories; no proof was verified.
- Very recent items may be unindexed; GitHub search covers issues and repository descriptions, not all file contents.

## CORRECTION 2026-12-23 (second pass by a fresh skeptic; raw record `review/prior_art_second_pass.json`)
- The Zenodo counts above are VOID: every Zenodo query in `papers/github_zenodo_search.txt` returned HTTP 406. Zenodo is unsearched.
- Missed above: L. Cheng and N. K. Yip, Physica D 297, 1-32 (2015), sec. 5 (driven low-friction reduction, stationary state and mean velocity for the cosine
  potential; diffusion coefficient named, not pursued). Open copy: math.purdue.edu/~yipn/papers/diffTiltedPotentialFINAL.pdf.
- Hairer and Pavliotis Prop. 4.1 (g D >= Lam2 at every friction) and Seifert arXiv:2609.21833v2 (non-negative differential mobility in 1D: open) are relevant.
- OpenAlex worked this time: the lists of papers citing arXiv:1712.01216, 1912.01469, 0707.2352 and Lindner-Sokolov 2016 were read by title and screened by
  abstract (35 records have no abstract). Nothing states either theorem.
- Still unread: Lindner and Sokolov 2016 (abstract only), Fischer's 2020 thesis (bot check on the repository, not bypassed), Risken's book, Risken and
  Vollmer 1979, Melnikov 1991, Pollak et al. 1993, Ferrando et al. 1993.

