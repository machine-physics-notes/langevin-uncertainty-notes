Written before the low-friction runs of full.py (only g = 0.2 and 0.05 at F = 1 had been run, to time the solver). V = cos x.
Reduced process: F = 1: Theta_3 -> 0.632436, Theta_4 -> 1.234605.  F = 0.5: Theta_3 -> 0.174291, Theta_4 -> 0.301158.
Expected approach: corrections of order sqrt(g). Test: fits in powers of sqrt(g) over g = 0.1 to 0.00625 must extrapolate to these within about 1%.
RESULT of the test above: NOT met. Polynomials in sqrt(g) land 1.3 to 2.0% too high, by nearly the same factor for all four coefficients, including Theta_1.
Second prediction (written before the next runs): the missing terms are sqrt(g) ln g; then (a) fits with 1, sqrt(g), sqrt(g) ln g, g ln g, g must agree with the reduced
values within 0.3%, (b) the pure sqrt(g) fits must move closer when the window moves to smaller g, (c) finer grids must not move the data by more than 0.1%.
RESULT of the second prediction: (c) FAILED and explains everything: refining the grid moved the data by up to 0.4%, so the first data were not resolved (my acceptance
test, last three velocity modes below 2e-4, was too weak). (a) and the ln g idea are WRONG: on resolved grids (last modes below 3e-6; `conv_g*.txt`) fits in powers of
sqrt(g) alone, over the 4 to 6 smallest g (0.0044 to 0.025), give Theta_1..4 within 0.03% of the reduced values at F = 1, and log terms make the fits worse.
So the FIRST prediction (within 1%) is met once the grids are resolved. The files full_F*.txt, fine_F*.txt, chk_*.txt, out_extrap.txt are the unresolved data.
