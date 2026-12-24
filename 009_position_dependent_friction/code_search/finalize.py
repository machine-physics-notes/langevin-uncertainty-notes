import json,glob
B=''
J=lambda f:json.load(open(B+f))
R=[dict(json.load(open(f)),file=f.replace('\\','/').split('breaker/')[1]) for d in ('runs','runs_batch1') for f in sorted(glob.glob(B+d+'/*.json'))]
b=[r for r in R if r['mode']=='B']; c=[r for r in R if r['mode']=='C']
m=[]
for g in sorted({r['g'] for r in b}):
    q=[r for r in b if r['g']==g]; e=dict(g=g,evaluations=sum(r['evaluations'] for r in q),rejected=sum(r['rejected'] for r in q),
        min_literal_lam4_Vp2_over_D=min(r['min_literal_lam4Vp2_over_D'] for r in q),min_lam4_g2_over_D_unnormalised=min(r['min_lam4_g2_over_D'] for r in q))
    for r in q:
        k={'range':'min_lam4_g2_over_D_range2','slope':'min_lam4_over_D_Vp2'}.get(r['obj'],'fixed_range_%s_lam4_g2_over_D_range2'%r['obj'][1:])
        if k not in e or r['best']<e[k]['value']: e[k]=dict(value=r['best'],range=r['range'],lam4=r['lam4'],D=r['D'],lam4_over_D=r['lam4']/r['D'],converged=r['best_converged']['ok'],file=r['file'])
    m.append(e)
res=dict(
 solver_validation=[*J('validation1.json'),*J('validation2.json'),{'finite_force_solver2':'cos g=1 lam4 1.217594,1.212835 at f=.05,.025 -> 1.21125; g=.1 Q/2=2.343752 (F=1), 7.111539 (F=2)'},{'reduced_process':'cos .128850 .140072; second potential .133782 .134611; driven 1.282224 2.260892 8.358126'}],
 constant_friction=dict(evaluations=sum(r['evaluations'] for r in b),rejected_unresolved=sum(r['rejected'] for r in b),smallest_normalised=m,any_negative=any(r['n_negative'] for r in b),details='DE over 4 von Mises bumps/pits (width .08-1.5) + skew term, seeded with billiard, barrier-well-barrier, pit, two-scale, sawtooth shapes; range .2-6. Friction runs that share a g are pooled. Sources: runs/, runs_batch1/, search_log*.txt'),
 position_dependent_friction=dict(note='A GENERALISATION: does not refute the conjecture (constant friction).',
  reduced_process=dict(zero_force='Lam4 >= 0 for every V and gam(x) >= 0: short proof in reduced_theorem.txt; numerics c_red_scan.txt, c_red_opt.json',driven='q(F)<1 at strong drive if friction sits on potential maxima: c_red_driven.json; q = 1 - 4 Cov_x(gam,V)/F^2 (mean gam 1)'),
  full_solver=dict(equilibrium=J('c_confirm2.json'),simple_scans=['c_simple.json','c_simple2.json'],strong_drive=J('c_confirm.json'),strongest_equilibrium_negatives=J('c_local.json'),search=[{k:r[k] for k in ('g','obj','evaluations','rejected','best','lam4','D','range','gam_std','n_negative','best_converged','x','file')} for r in c]),
  any_negative=True,confirmed_by_second_method=True,monte_carlo_equilibrium=J('mc4.json'),finite_time_expectation_for_monte_carlo=J('finite_time.json'),monte_carlo_strong_drive=J('mc.json'),
  parameters='equilibrium: V=-0.43 cos x, friction 1+0.9 cos x (largest at the potential minimum), m=T=1: D=1.045807, lam4=-0.128216. strong drive: V=cos x, friction 0.4(1+0.9 cos x), f=1.6: Q/2=0.915785 (constant friction 0.4: 1.066090)'),
 other_kinetic_energy=J('d_kin.json') if glob.glob(B+'d_kin.json') else {},
 caveats=['Brief reference gD->0.21492 is not V=cos x: it is V=cos x+.4 sin x-1.2cos2x+.9sin2x (008 out_k4_test); for cos x the limit is 1/I0(1)^2=0.62386; both reproduced.',
  'Search rejects cases with spectral tail >1e-4 (relative lam4 error up to about 4e-3 below that); best of each run re-converged separately, see converged flags.',
  'Evaluation counts per friction are modest (hundreds to thousands); absence of negatives is evidence only.',
  'Batch 1 was stopped part-way for speed (friction .05-.2 only); an unfinished run leaves no record.','Not refereed; same model family as the authors.'])
json.dump(res,open(B+'result.json','w'),indent=1)
print('B evals',res['constant_friction']['evaluations'],'rej',res['constant_friction']['rejected_unresolved'],'neg',res['constant_friction']['any_negative'])
for e in m: print(e['g'],e['evaluations'],e['rejected'],{k[:28]:(round(v['value'],4),round(v['range'],2),round(v['lam4_over_D'],3),v['converged']) for k,v in e.items() if isinstance(v,dict)},'lit %.2g'%e['min_literal_lam4_Vp2_over_D'])
for r in c: print('C',r['g'],r['obj'],r['evaluations'],'best',r['best'],'range',r['range'],'neg',r['n_negative'],r['best_converged']['ok'],r['lam4'],r['D'])
