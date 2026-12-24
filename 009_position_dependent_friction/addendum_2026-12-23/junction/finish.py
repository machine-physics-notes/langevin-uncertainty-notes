import json,os,glob
from math import sqrt,tanh
from solver import conv
S=json.load(open('sources_fixed.json')); J=S['J1']; P=J['central']; k=1.380649e-23; e=1.602176634e-19;h=6.62607015e-34
R={(r['case'],r['i']):r for f in ('scan_central.json','scan_variants.json') for r in json.load(open(f))}
print('J1 table: i, V uV, f_J GHz, hf_J/kT, Q/2, deficit %, 4kTV/I V^2/Hz')
for i in (.3,.4,.5,.6,.8,1.0,1.5,2,3,4.5):
    r=R[('central',i)]; V=r['V_uV']*1e-6; print(i,round(V*1e6,1),round(2*e*V/h/1e9,1),round(2*e*V/(k*6.9),3),round(r['Q'],5),round(100*(1-r['Q']),2),'%.3g'%(4*k*6.9*V/(i*P['Ic_A'])))
# post-hoc (not in sources_fixed): line impedance Z0=R_J/0.0887 in parallel, phase independent
Z0=13.6/0.0887; Rp=1/(1/13.6+1/Z0); ep=-0.771*Rp/13.6; g=P['g']*13.6/Rp
for i in (.4,.5,.6,1.0): print('post-hoc loaded by line Z0=%.0f: R=%.2f eps=%.3f i=%s Q/2='%(Z0,Rp,ep,i),conv(P['A'],g,ep,i*P['A'],N=50,K=12,Nmax=500,Kmax=60)['Q'])
var={c:{str(i):R[(c,i)]['Q'] for i in (.4,.5,.6,1.0)} for c in ('central',*J['variants'])}
cv=["Damping: J1 is underdamped (beta_c=52.6, needs > |eps|/4 = 0.19); printed fit numbers, I_J derived (source: Rudner/Claeson)",
"eps measured only at ZERO dc bias, 9.32 GHz (source); the violating state runs at 31-100 GHz (computed)",
"eps is temperature dependent and positive just below Tc (Rudner/Claeson text; Soerensen 1977, Pedersen 1978, 1980 re-analysis abstracts)",
"1980 re-analysis (abstract only) corrected these very data for spurious reflections and noise reduction of I_J; sign pattern of eps kept, magnitudes changed, R_J and C behaviour changed",
"BCS theory predicts eps>0 below the gap and a sign change with voltage; sign of eps disputed (arXiv:1104.2800, 1702.05070 full text)",
"Quantum: hbar wp/kT=0.095; hf_J/kT=0.36 at I/Ic=0.5, 0.69 at 1.0 (computed from source values)",
"Low-frequency noise precision: Koch et al. LBL-12134 reports 5% overall accuracy and 1/f noise typically 20% of total at 100 kHz, but on shunted junctions at 1.4-4.2 K, not on a cos phi junction",
"arXiv:1702.05070 (2017): phase-dependent thermal noise had not been observed experimentally"]
ci=["Nonlinear quasiparticle I-V (R_N=20 vs R_J=13.6 ohm): dynamic resistance different from V/I shifts S_V relative to 4kTV/I by itself and could mimic or hide the deficit",
"Heating at sub-nW power (about 0.8 nW at I/Ic=0.5) in an 18x18 um film junction at 6.9 K expected small, not checked",
"Current bias needs external impedance >> 14 ohm from dc to about 50 GHz; line loading (Z0 about 153 ohm if the printed 0.0887 is R_J/Z0) changes little (see finish_out.txt)",
"No published low-frequency noise measurement on an unshunted junction with measured negative eps was found in 34 requests; absence of evidence only"]
q=R[('central',.5)]
res={"self_id":"MODEL: Anthropic Claude Opus 5.6 | extended thinking: on (low effort) | knowledge cutoff: October 2026 | tools: web + code","verdict":"yes",
"one_line":"Yes at the level of the classical constant-parameter model: a measured Pb junction (6.9 K, eps=-0.771) has damping and temperature inside the violating region, with S_V(0) 8.6% below 4kTV/I at I/Ic=0.5; but eps was measured only at zero dc bias and 9.3 GHz, and nobody is known to have measured the noise.",
"criterion":"high-bias expansion Q/2 = 1 + (2 A eps + eps^2 g^2/2)/F^2 (first term given in the brief, second identified from numerics): violation at some bias if eps<0 and beta_c=A/g^2 > |eps|/4; agreed with all 135 map cells; numerical, not proven that none occurs below the line",
"junctions":[{"source":"S. Rudner, T. Claeson, J. Phys. Colloques 39 C6-604 (1978)","url":J['url'],"read":"full text","params":P,"A":P['A'],"g":P['g'],"eps":-.771,"min_Q_half":q['Q'],"at_I_over_Ic":.5,"V_uV":q['V_uV'],"deficit_percent":100*(1-q['Q']),"resolved":True,
 "note":"0.914 is the lowest value supported as the true steady state (centred-basis converged at A=52; wide-basis full solutions at A=1-13 approach it, ergodic_out.txt). At I/Ic=0.4: 0.887, true-steady-state status rests on an extrapolation in A. On the metastable running branch alone 0.868 at I/Ic=0.3 (65 uV); there the ergodic noise is dominated by locked/running switching and Q>>1. Below 0.3 UNRESOLVED. At I/Ic=1: 0.973.","variants_Q_half":var},
 {"source":"R. Rifkin, B. S. Deaver, Phys. Rev. B 13, 3894 (1976), Nb point contact","url":S['J2_partial']['url'],"read":"full text","params":S['J2_partial']['conversion'],"A":S['J2_partial']['conversion']['A'],"g":S['J2_partial']['conversion']['g'],"eps":None,"min_Q_half":None,"at_I_over_Ic":None,"resolved":False,"note":"C and the size of eps not reported; with C<=1 pF assumed, beta_c about 5e-4 or less: strongly overdamped, outside the region; not computed"}],
"map_file":"map.json","caveats_verified":cv,"caveats_inferred":ci,"requests_made":sum(l.startswith('REQ') for l in open('searches.txt',encoding='utf8')),
"files":sorted(x for p in ('*.py','*.txt','*.json','src/*.txt') for x in glob.glob(p))}
json.dump(res,open('result.json','w'),indent=1); print('requests',res['requests_made']); print(json.dumps(var,indent=0))
