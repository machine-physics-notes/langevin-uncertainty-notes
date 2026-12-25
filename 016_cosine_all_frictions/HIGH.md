# High-friction end: l4(g) > 0 for every g >= 50, V = cos x (main session, Claude Opus 5.6, 2026-12-24)
Independent of Theorem E of 010 (which gives g >= 8.96). Notation: MIDDLE.md. kap = K^{-1/2} <= e, c1^2 = 2(1 + kap^2) + g^2 kap^2, hb = kap + c1/g, Gam from M1.
Functions of x: q = 1 + chi' = c e^{V} (mean 1 over the circle, <chi> = 0), D0 = <q>, z = chi + eta' with -(z' + sin x z) = q - D0 (the free constant fixed by int (z - chi) dx = 0), <eta> = 0.
Trials: p1 = chi + (q/g) h_1, p2 = eta + (z/g) h_1. They cancel every residual at levels 0 and 1 [level 1: 1 + chi' - q = 0 and chi + eta' - z = 0; level 0: q' + sin x q = 0 and
q/g - D0/g + (z' + sin x z)/g = 0]. What is left:
  v + L p1 = (sqrt2 q'/g) h_2 = d_v* (q' h_1/g);    v p1 - D0/g + L p2 = (sqrt2 (q + z')/g) h_2 = d_v* ((q + z') h_1/g).
**Lemma H.** -L e = d_v* w + h, <h> = 0. The w-part has ||d_v e|| <= ||w||/g and ||Pi e|| <= hb ||w|| [M1 with <d_v* w, v w'> = <w, w'>: b <= c1 a + kap ||w||, a <= ||w||/g];
the h-part has ||e|| <= Gam ||h||, ||d_v e|| <= sqrt(Gam/g) ||h||.
e1 = phi1 - p1: a1 := ||d_v e1|| <= ||q'||/g^2, b1 := ||Pi e1|| <= hb ||q'||/g, ||(1-Pi) e1|| <= a1.
e2 = phi2 - p2: extra source v e1 - <v e1> = d_v*(Pi e1) + [v (1-Pi) e1 - mean], the bracket has norm <= 2 a1 + a1. So
a2 := ||d_v e2|| <= (||q + z'||/g + b1)/g + 3 a1 sqrt(Gam/g),   b2 := ||e2|| part <= (||q + z'||/g + b1) hb + 3 a1 Gam  (b2 bounds ||Pi e2|| plus nothing smaller; ||(1-Pi) e2|| <= a2).
|D - D0/g| = |<v e1>| <= a1.
l4 = <R phi2, v phi1> + D <R phi1, phi1>; at the trials this is  l0 = [<eta q> - <z chi>]/g + (D0/g)(||chi||^2 - ||q||^2/g^2). Error terms, in the order of the code:
<R e2, v p1> with v p1 = chi h_1 + (q/g)(1 + sqrt2 h_2);  <R p2, v e1> = <eta, level 1 of e1> - <z (1 + sqrt2 h_2), e1>/g;  <R e2, v e1>;  (D - D0/g) ||phi1||^2;  (D0/g)(2||p1|| E1 + E1^2).
Each error term times g is non-increasing in g (Gam/g and hb decrease), and g l0 is non-decreasing, so one evaluation at g = 50 covers all g >= 50:
g l4 >= 0.167 there (`high.py`; limit g l4 -> 0.8907754618 = <eta q> - <z chi> + D0 ||chi||^2, the overdamped value). Trapezoid rule with 256 nodes on entire periodic functions: error far below 1e-12. QED
