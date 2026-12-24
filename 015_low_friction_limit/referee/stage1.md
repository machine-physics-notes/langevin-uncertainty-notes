# Stage 1 (written before opening PROOF.md, full.py, reduced.py or any of their outputs)
Own code: ref_full.py (Fourier x Hermite, cumulant series by bordered solves), ref_reduced.py (finite elements on the energy tree, any V), ref_cos_exact.py (elliptic integrals), ref_more.py.
Potentials: cos x; lop1 = cos x + 0.3 sin 2x; lop2 = cos x + 0.9 cos(2x+0.7) (two unequal wells, two unequal barriers).

Claim 1: own derivation. Averaging gives, on each edge, T^{-1}[(S f')' - S f' + sigma L (F f' + kappa f)] = Theta f, S' = T, f continuous, fluxes S f' balanced at each vertex
(the F term adds nothing to the vertex rule). Numerics lop2, F=0, Theta_2 at g=.1,.03,.01: .07166,.05475,.04752; fit a+b sqrt g+c g gives .0392, reduced value .03892.
F=1: Theta_3 fit .154 (reduced .1497), Theta_4 fit .295 (reduced .2836). Consistent (corrections of size sqrt g). Believed true.
Claim 2: adjoint in L2(e^{-v^2/2-V}) plus v -> -v maps the tilted generator at kappa to that at -kappa-F. Exact at each g. TRUE. Numerics agree to 1e-8.
With u = kappa+F/2, Theta = G(u^2,F), G(F^2/4,F)=0: Theta_1 = F G_w, Theta_2 = G_w + F^2 G_ww/2, so F Theta_2-Theta_1 = F^3 G_ww/2, b = G_ww/2, b(0)=Theta_4(0). TRUE.
Claim 3: same G gives Theta_3 = F G_ww + F^3 G_www/6 = 2 b(F) F + O(F^3). So the claim is FALSE by a factor 2: Theta_3 = 2 b(0) F + ...
Numerics: cos reduced, F=.1: Theta_3/F = .282666, Theta_4(0) = .140070, 2 b(.1) = .281020. lop2 g=.3, F=.02: .28206 against .14116.
Remainder: O(F^3) needs b even in F. True when V has a reflection symmetry, and for the reduced process (swap of right and left). For lopsided V at fixed g it is only O(F^2):
lop2 g=.3, F=.02: Theta_3/F = .282064 at +F and .282803 at -F, so b'(0) is not 0. Always true: Theta_3 = 2 b(F) F + O(F^3).
Claim 4: follows from claim 1 with convergence locally uniform in complex F near [0,F2] (b_g -> b_0 uniformly, b_0 > 0 on [0,F2]). Numerics give ratio > 1 throughout. Believed true.
Claim 5: ref_cos_exact gives .632436, 1.23460(5). TRUE.
