import json
d=json.load(open("det.json")); s=json.load(open("sim.json")); s2=json.load(open("sim2.json"))
sid="MODEL: Anthropic Claude Opus 5.6 (claude-opus-5-6) | extended thinking: on, low effort setting (brief asked for high) | knowledge cutoff: 2026-10 | tools: Bash, Python 3.14 (numpy, scipy, numba), no web"
def S(r):
    D,e=r['D']['200.0']; D6,e6=r['D']['600.0']
    return f"dt={r['dt']} v={r['v']:.5f}+-{r['ve']:.5f} D(lag200)={D:.4f}+-{e:.4f} D(lag600)={D6:.4f}+-{e6:.4f} Q/2(lag200)={r['Q2']:.4f}+-{r['Q2e']:.4f}"
sims={}
for tag,L in (("run1 (half started in locked well, burn 150)",s),("run2 (uniform start, burn 400 or 600)",s2)):
    for r in L: sims.setdefault(r['name'],[]).append(tag+": "+S(r))
V={
"D1":dict(verdict="CONFIRMED",my_value="v=5.490008, D=0.2949457, Q/2=0.416732",note="Stable to about 7 digits in K, N and velocity basis (shifted basis). Direct simulation agrees within its roughly 1% errors."),
"D2":dict(verdict="CONFIRMED",my_value="spectral gap 0.0562 (relaxation time 17.8); slow mode carries 0.00607 of D=0.2949 (2.1%)",note="Zero eigenvalue is simple among the computed modes. A locked state DOES exist (x=5.938, barrier 0.685 kT, Gam=0.026 there), but it empties with time 17.8 and is already included in D. Simulated D shows no significant growth with lag from 50 to 600."),
"D3":dict(verdict="CONFIRMED",my_value="Q/2=25.0610 (v=1.528541, D=4.938415)",note="Simulation agrees; finite-lag bias is negative."),
"D4":dict(verdict="CONFIRMED",my_value="Q/2=0.72483 (v=5.032032, D=0.470210)",note="Simulation agrees."),
"D5":dict(verdict="REFUTED",my_value="Q/2=6.7469 (v=3.351713, D=2.91531)",note="Doubling g destroys the violation. Simulation at lag 600, dt 0.005: D=2.855+-0.036, Q/2=6.60+-0.08, still rising with lag toward the solver value. Claimed 0.52 excluded."),
"D6":dict(verdict="CONFIRMED",my_value="x0+0.15: Q/2=0.41189 (v=5.237272, D=0.278099); x0-0.3: Q/2=4.95269 (v=5.541851, D=3.538414)",note="At x0-0.3, 84% of D is the slow trapping mode (gap 0.109). At x0+0.15 see slow_mode.")}
slow=dict(changes_D1_or_D2=False,
 point_d="Gap 0.0562, time 17.8. The stationary D from the resolvent is the infinite-time value and contains this mode in full: 0.00607 of 0.29495. The deterministic calculation has no initial condition, so well-start survivors cannot affect it.",
 x0_plus_015="Gap 0.02478, time 40, Gam at the well 0.0090. The mode carries only 0.00011 of the stationary D=0.2781. In run1 half the paths were started in the well; exp(-150*0.02478)=2.4% weight had not decayed after burn-in, which inflated D to 1.03+-0.08 and lowered v. This is an initial transient. With uniform start and burn 600 the simulation returns to the solver value.",
 point_d_run1="Same start gives a residual weight exp(-150*0.0562)=2e-4, a few paths of 20000, so run1 D1 rows may be slightly contaminated; run2 D1 rows are the clean ones.",
 warning="A finite simulation started in the well, or with a short burn-in, overestimates D.")
doubts=["The violation is fragile to friction strength: 2g gives 6.75, 4g gives 33.85, while g/2 gives 0.621; x0-0.15 gives 0.756 (extra solver runs, not simulated).",
"The unshifted Hermite basis (centre 0, width 1) makes D jitter by up to 1e-4 relative at N>=300, fails outright at g/2 (negative v), and shows extra eigenvalues absent from the shifted bases. I treat those as spurious.",
"Spectrum searched near zero only (up to 14 modes); uniqueness rests on the simple zero eigenvalue there plus nondegenerate noise (Gam>0), not on a separate proof.",
"Simulation error on D is about 0.5 to 1%, so it checks the solver at that level only."]
json.dump(dict(self_id=sid,method="Own Fokker-Planck solver: Fourier (|k|<=K) x N Hermite modes in v (centre u, width s), block-tridiagonal LU; D=<v|(-L)^-1|(v-<v>)p0>; spectrum by shift-invert Arnoldi; slow-mode share by contour integral. Simulation: BAOAB with exact OU step at frozen x, 40000 paths, 600 time units after burn-in.",
 convergence_table=dict(columns=["u","s","K","N","v","D","Q/2"],rows=d["conv"],claims=d["claims"]),simulations=sims,verdicts=V,slow_mode=slow,which_claim_is_planted="D5",doubts=doubts),open("report.json","w"),indent=1)
with open("report.txt","w") as f:
    w=lambda *a:print(*a,file=f); w(sid,"\n")
    for k,v in V.items(): w(k,v["verdict"],"|",v["my_value"],"|",v["note"])
    w("\nPlanted false claim: D5\n\nSlow mode")
    for k,v in slow.items(): w("-",k+":",v)
    w("\nConvergence D1 (u s K N v D Q/2)")
    for r in d["conv"]: w(*r[:4],*["%.7f"%z for z in r[4:]])
    w("\nSimulations"); [w(k,x) for k,L in sims.items() for x in L]
    w("\nDoubts"); [w("-",x) for x in doubts]
