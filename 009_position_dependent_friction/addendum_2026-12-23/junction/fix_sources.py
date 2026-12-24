import json,datetime,os
from math import sqrt,pi
D=os.path.dirname(os.path.abspath(__file__)); P=D+'/sources_fixed.json'; assert not os.path.exists(P)
h=1.054571817e-34; e=1.602176634e-19; k=1.380649e-23; s=h/(2*e)
def conv(Ic,R,C,T,eps):
    A=s*Ic/(k*T); wp=sqrt(Ic/(s*C)); Q=wp*R*C
    return dict(Ic_A=Ic,R_ohm=R,C_F=C,T_K=T,A=A,wp=wp,Q_J=Q,beta_c=Q*Q,g=sqrt(A)/Q,eps=eps,volt_unit_V=sqrt(k*T/C),hwp_over_kT=h*wp/(k*T))
f0=9.32e9; IcR=2*pi*f0*s/0.0944; Ic=IcR/13.6; R=13.6;C=6.23e-12;T=6.9
Ic_alt=2*pi*f0*s/0.0887/13.6
ICRN=Ic*20
gap=2*sqrt(ICRN*4*(k*T/e)/pi)
J={'written_at':datetime.datetime.now().astimezone().isoformat(),
'solver_run_on_real_junction_before_this_file':False,
'J1':{'name':'Rudner & Claeson 1978, Pb/oxide/Pb 18x18 um tunnel junction, plasma resonance by 9.32 GHz reflection',
 'url':'https://hal.science/jpa-00217710/document','read':'full text (text layer; figures not viewed)',
 'origin':{'eps,R_J,C,T,R_N':'p. C6-605, caption of Fig. 2: xi=-0.771, R=13.6 ohm, C=6.23 pF, 6.9 K, R_N=20 ohm; equation p. C6-604: I=I_J sin+(1+xi cos)V/R_J+C dV/dt (same sign convention as ours)',
  'I_J':'NOT printed; derived from the printed fit parameter 0.0944 = hbar w/(2e I_J R_J) with f=9.32 GHz (p. C6-605). The text layer garbles the two symbols; if the two printed numbers 0.0887/0.0944 are swapped I_J becomes %.2f uA'%(Ic_alt*1e6),
  'errors':'p. C6-605: xi +-0.2, R_J/R_N +-0.3, C +-6% (for the Fig. 1 data)'},
 'check':'I_J R_N = %.0f uV at 6.9 K; Ambegaokar-Baratoff near Tc then gives a gap voltage 2Delta/e of about %.0f uV (own estimate)'%(ICRN*1e6,gap*1e6),
 'central':conv(Ic,R,C,T,-0.771),
 'variants':{'eps-0.2':conv(Ic,R,C,T,-0.971),'eps+0.2':conv(Ic,R,C,T,-0.571),'R_low':conv(Ic,7.6,C,T,-0.771),'R_high':conv(Ic,19.6,C,T,-0.771),'swap':conv(Ic_alt,R,C,T,-0.771)},
 'bias_scan_I_over_Ic':[0.05,5.0],'gap_limit_I_over_Ic_at_constant_R':gap/IcR},
'warning':'1980 re-analysis by the same line of work (J. Appl. Phys. 51, 5058, abstract only) corrected these data for external reflections and noise reduction of I_J: eps still positive near Tc and negative lower down, less sharply peaked, R_J smoother, C constant. Corrected numbers for this junction not available to me.',
'J2_partial':{'name':'Rifkin & Deaver 1976 Nb point contact','url':'https://physics.umd.edu/courses/Phys798C/AnlageSpring24/Rifkin_and_Deaver_p3894_1.pdf','read':'full text',
 'values':'Ic=4.1 uA (p.3899), 4.2 K (Fig. 3), G up to about 5 per ohm for large-Ic contacts (p.3897, comparison sign lost in the text layer), capacitance "negligible" (p.3895), eps<0 but the authors say (1+eps cos) does NOT represent G well (p.3900)',
 'conversion':conv(4.1e-6,0.2,1e-12,4.2,-1.0),'note':'C=1 pF is MY generous upper bound, not a source value: g is then a LOWER bound; overdamped'},
'not_convertible':{'Soerensen/Mygind/Pedersen 1977,1978 Sn-O-Sn':'abstracts only: eps of order -1 for T/Tc<~0.96, positive above; Ic,R,C in the paywalled text','Pedersen/Finnegan/Langenberg 1972 Pb':'abstract only: expected size, opposite sign; no numbers','Vincent/Deaver 1974':'abstract only: alpha about -1','Falco/Parker/Trullinger 1973':'abstract only'}}
json.dump(J,open(P,'w'),indent=1); print(open(P).read())
