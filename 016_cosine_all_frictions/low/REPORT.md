# L1 report: the low-friction end for V = cos x
AI-generated (Claude Opus 5.6), 2026-12-24. Not peer reviewed. Read by referee sessions of the same model (`../referee2/REPORT.md`, and Lemmas A and B by two readers).

## Result
**g0 = 1/5 (PROVED, computer-assisted): g^3 l4(g) >= 0.0554 for every 0 < g <= 1/5.** (l4, not 24 l4.) With other certificates: >= 0.0832 on (0, 1/10], >= 0.1044 on (0, 1/50], >= 0.0267 on (0, 3/10].
The certified middle interval of the first route of the day starts at 0.0033, so the two ranges overlap by a factor 60 (in the final division, in the README, the ranges meet at g = 1/5).
No boundary-layer trial function is needed. Two facts replace it: a one-sided bound for l4 (Lemma A) and a monotonicity in g (Lemma B), by which one finite certificate AT g1 serves every g <= g1.

## Proof
Notation: T = -L/g = S - A/g, D = d_v, D* = v - D, S = D*D, <,> and |.| of L2(mu), w(x) = e^{-cos x}/(2 pi I0), I0 = I_0(1), <f>_w = int f w dx, |f|_w its norm. h_n = normalised Hermite functions. Pi = average over the velocity.
Phi1 = g phi1, Phi2 = g^2 phi2, Phi3 = g^3 phi3, Lam2 = g D (diffusion coefficient), Lam4 = g^3 l4. Then T Phi1 = v, T Phi2 = v Phi1 - Lam2, T Phi3 = v Phi2 - Lam2 Phi1, all of mean zero, Lam4 = <v Phi3>.
Function space (015, Setting, (P), (G), Steps 0 and 3): Phi_j are in Hhyp = {f, Df in L2, Af in H-1v}; there <Af,h> = -<f,Ah>; multiplication by v maps H1v to L2. Every test function below is in Hhyp.
For f odd in v, |Df| >= |f| (Gaussian Poincare). For q odd in v put |q|_* = sup <q,f>/|Df| over odd f; then |q|_* = |u| for u = D S^{-1} q, which obeys D*u = q; for q = sum q_n(x) h_n(v), |q|_*^2 = sum <q_n^2>_w / n.
Split Phi1 = e1 + o1 (even + odd in v). If T Phi = h then S e - A o/g = h_even and S o - A e/g = h_odd. So S e1 = A o1/g and S o1 = v + A e1/g. Phi1 is odd under (x,v) -> (-x,-v), so e1 is odd in x.

**Step 1 (identity).** Lam4 = <R Phi2, T Phi2> + Lam2 <R Phi1, Phi1>. [T* = R T R and v = -R v give <v,Phi3> = -<R Phi1, T Phi3>; insert the equations.]

**Lemma A.** For every v-even e in Hhyp, with h_e = v o1 - Lam2 and h_o = v e1,
  Lam4 >= 2 <h_e, e> - |De|^2 - |h_o + A e/g|_*^2 + Lam2 (|e1|^2 - |o1|^2).
Proof. Let Phi2 = e2 + o2 and o = S^{-1}(h_o + Ae/g), so |h_o + Ae/g|_*^2 = <o,So>. <R Phi2, T Phi2> = <e2,h_e> - <o2,h_o>. Expanding with the two equations and the antisymmetry of A,
  <e2,h_e> - <o2,h_o> - [2<h_e,e> - |De|^2 - <o,So>] = |D(e2 - e)|^2 + |D(o2 - o)|^2 >= 0. QED (Only So is used, never Ao.)

**Lemma B.** Let q be odd in v, g1 > 0, e~ any v-even finite expansion, u the function with D*u = q + A e~/g1. For every g put t = g/g1.
(i) <q, o1> = <u, Do1> + t <De~, De1>.
(ii) For the source q = v one has Lam2(g) <= |u|^2 + t^2 |De~|^2, so the value at t = 1 is a bound for all g <= g1.
Proof. <q,o1> = <D*u,o1> - <Ae~,o1>/g1, and -<Ae~,o1> = <e~,Ao1> = g <e~,Se1> = g <De~,De1>. For (ii), Lam2 = <v,o1> and |Do1|^2 + |De1|^2 = <T Phi1,Phi1> = Lam2; Cauchy-Schwarz. QED
(In fact g D is an increasing function of g and concave in g^2: it is the infimum over even e' of 1 - 2<sin x, e'> + g^2|De'|^2 + |A e'|_*^2. This remark is not used.)

**Step 2 (choice of e).** e = a (E - Ebar) - g R1(x), Ebar = <E> = 1/2 - I1/I0, R1' = Pi e1 (its plain integral is zero because it is odd in x), int R1 dx = 0. Then A e = -g v Pi e1, so
  |h_o + Ae/g|_*^2 = |v (1-Pi) e1|_*^2 and |De|^2 = a^2 <v^2> = a^2.
(2a) |v (1-Pi) e1|_*^2 <= kappa |De1|^2 with kappa = 1.7. With b_n = sqrt(n) (e1)_n, n = 2,4,..., the left side is b_2^2 + sum_{m=3,5,...} (b_{m-1}/sqrt(m-1) + b_{m+1}/sqrt(m))^2, integrated over x. Use
  (y+z)^2 <= (1+th)y^2 + (1+1/th)z^2 with th = 0.4 for m = 3 and th = 1 otherwise. Coefficient of b_2^2: 1 + 1.4/2 = 1.7; of b_4^2: 3.5/3 + 2/4 < 1.667; of b_n^2, n >= 6: 2/(n-1) + 2/n < 0.734.
(2b) The R1 term. S e1 = A o1/g tested with functions of x says that e^{-cos x} Pi(v o1) is constant, so Pi(v o1) = Lam2 I0 e^{cos x} and -2g <h_e,R1> = 2 g Lam2 <R1>_w.
  Let W(x) = chat + 2 sum_{k>=1} (-1)^k I_k(1)/(I0 k^2) cos kx, om = I0 e^{cos x} W, chat >= 0 a number. Then om w = W/(2 pi) and W''/(2 pi) = -(w - 1/(2 pi)). Test S o1 = v + A e1/g with v om(x), and use v^2 - 1 = D*v:
    <R1>_w = g G0 - <De1, v om'>,   G0 = int om (w - Lam2/(2 pi)) dx = chat (1 - Lam2 I0^2) + 2 Lam2 sum_{k>=1} (-1)^{k+1} I_k(1)^2/k^2,   which is >= 0 if Lam2 I0^2 <= 1.
  So 2 g Lam2 <R1>_w >= -2 g Lam2 |om'|_w |De1| >= -beta2 |De1|^2 - (g Lbar |om'|_w)^2/beta2, where Lbar >= Lam2 on (0,g1] comes from Lemma B(ii), and Lbar I0^2 < 1 is checked.

**Step 3 (comparison with an energy function).** p = c sign(v) (E-1)_+, c > 0: p is in Hhyp and A p = 0. Put delta = o1 - p, l = 2<v,p> - |Dp|^2, X^2 = |D delta|^2 + |De1|^2.
<Do1,Dp> = <v + Ae1/g, p> = <v,p>, hence Lam2 = l + X^2 and <delta,v> = Lam2 - <v,p> = X^2 + l - <v,p>. Let Q = a v(E - Ebar) - s v with a number s > 0. Then
  2a<v o1,E - Ebar> = 2a<p,v(E - Ebar)> + 2<delta,Q> + 2s(X^2 + l - <v,p>),
  <delta,Q> = <D delta,u> + t <De1,De~> with D*u = Q + Ae~/g1 (as in Lemma B(i); <Ae~,p> = 0 because A p = 0),
  Lam2 |o1|^2 <= (l + X^2)(1 + 1/beta)|p|^2 + Lbar (1+beta) |D delta|^2.

**Step 4 (sum).** Dropping Lam2|e1|^2 >= 0 and the G0 term >= 0,
  Lam4 >= C0 + c_o |D delta|^2 + 2<D delta,u> + c_e |De1|^2 + 2t<De1,De~> - (g Lbar |om'|_w)^2/beta2,
  C0 = 2a<p,v(E-Ebar)> - a^2 + 2s(l - <v,p>) - l(1+1/beta)|p|^2,   c_o = 2s - (1+1/beta)|p|^2 - Lbar(1+beta),   c_e = 2s - (1+1/beta)|p|^2 - kappa - beta2.
If c_o, c_e > 0, completing the squares gives, for ALL 0 < g <= g1,
  **Lam4 >= C0 - |u|^2/c_o - |De~|^2/c_e - (g1 Lbar |om'|_w)^2/beta2.**       (*)

**Step 5 (numbers).** <v,p> = 4 pi c e^{-1}/Z and <p,v(E-Ebar)> = (3 - Ebar)<v,p>, Z = sqrt(2 pi) 2 pi I0. |Dp|^2 and |p|^2 are integrals over x of erfc expressions. |u|, |De~| are finite sums with <cos kx>_w = (-1)^k I_k(1)/I0.
`verify.py cert_1_5_6_16.json` evaluates (*) in Arb ball arithmetic from a certificate of 2 x 48 integers (e~ for (*) and e~ for Lbar) and seven 4-digit decimals. QED

## Numbers (balls of radius below 1e-13; `out_verify.txt`)
g1 = 1/5: a = 0.4151, s = 1.1654, beta = 1.2603, beta2 = 0.0652, c = 0.5086, chat = 1.08, Lbar = 0.2723; |p|^2 = 0.046543, <v,p> = 0.117914, l = 0.121967; c_o = 1.63185, c_e = 0.48213;
C0 = 0.115385, |u|^2/c_o = 0.03350, |De~|^2/c_e = 0.02327, last term 0.00315; bound **0.055469**.
Other certificates (cert_*.json), lower bound of g^3 l4 on (0,g1]: 1/50: 0.10446; 1/20: 0.09736; 1/10: 0.08322 (6x16), 0.08426 (8x24); 1/5: 0.05546 (6x16), 0.05575 (8x24); 3/10: 0.02679.
Against the spectral solver of note 008 (NUMERICAL, `out_check_steps.txt`; each identity and inequality separately, at g = 0.2, 0.1, 0.0125): identities agree to 7 decimals or better, all bounds lie on the right side.
Chain at g = 0.2: true 0.33760 >= Lemma A 0.27755 >= Step 4 before the squares 0.14148 >= (*) 0.05547. At g = 0.0125: 0.17871 >= 0.15711 >= 0.12307 >= 0.08178 (last one with the actual t).

## Gaps
- Referee sessions of the same model have read it. Given the inputs named next, no unproved numerical step is left. It rests on 015 Steps 0 and 3 for existence and uniqueness in Hhyp, for <Af,h> = -<f,Ah> there (Albritton, Armstrong, Mourrat, Novack, as cited in 015; not re-read here), and for l4 = the k^4 coefficient of Theta = <v phi3>.
- Trust in python-flint (Arb) for sums, erfc and `acb.integral`; the integrands are entire functions. The floating-point optimiser (`make_cert.py`, other code) gives the same numbers.
- The Fourier tail of om' beyond k = 40 is covered by an added ball 1e-40, by estimate (I_41(1) is about 1e-62); the estimate is stated, not computed in the script. The same holds for the tail of the I_k series after 60 terms.
- What a referee should check first: Lemma A's expansion, the signs of c_o and c_e in Step 4, and (2b), the least obvious step (its total size is only 0.003).

## Dead ends / not needed
- Explicit layer trial functions with cut-off delta = kappa sqrt(g): not carried out. (Lam2 minus its limit is about 0.26 sqrt(g) numerically, but only its value at g1 matters.)
- The crude Lbar = 1 instead of the first certificate also works in floating point (about 0.04 at g1 = 1/10, without the R1 term), at a loss of about half.
- Better trial functions (quadratic chi, better p, a sign(v) H(E) term) raise the bound at g1 = 0.2 from 0.055 to 0.079 and keep it positive (0.034) at g1 = 0.4 (NUMERICAL, `opt.py`, R1 term only allowed for by a fixed 0.05). Not needed.
Files: verify.py (the computation in the proof), cert_*.json, make_cert.py + sch.py (search, floating point), check_steps.py (test against k4.py), red.py, true.py, opt.py, opt2.py, opt3.py (exploration).
