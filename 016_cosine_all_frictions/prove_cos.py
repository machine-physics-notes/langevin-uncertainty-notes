# One command for the base case V = cos x: certifies l4(g) > 0 for every g > 0 (three overlapping pieces). A few seconds.
import subprocess, sys, os
if sys.flags.optimize: raise SystemExit('run without -O: verify.py uses assert')
os.environ.setdefault('OMP_NUM_THREADS', '2')
from middle import certify as mid
from asym import certify as top
def need(ok, what):
    if not ok: raise SystemExit('NOT CERTIFIED: ' + str(what))
here = os.path.dirname(os.path.abspath(__file__)); G1, G0 = 0.2, 5.0; low = 'low1' if os.path.isdir(os.path.join(here, 'low1')) else 'low'
o = subprocess.run([sys.executable, 'verify.py', 'cert_1_5_6_16.json'], cwd=os.path.join(here, low), capture_output=True, text=True, env={k: v for k, v in os.environ.items() if k != 'PYTHONOPTIMIZE'}); need(o.returncode == 0, o.stderr)
line = o.stdout.strip().splitlines()[-1]; print('low  (0, 1/5]:', line); need('positive: True' in line and 'g1 = 1/5' in line, line)
b = 1.01*G0; end = b
while b > G1:
    gc = b/1.24*1.0005; r = mid(gc, .24, 40, int(60 + 60/gc), 24, verbose=False); need(r['minlo'] > 0 and r['gb'] >= b, r)
    print(f"cell [{r['ga']:.5f}, {r['gb']:.5f}]: g^3 l4 >= {r['ming3']:.4f}   (total error bound {r['err']*gc**3:.1e})"); b = r['ga']
need(b < G1*0.999, b)
t = top(1.0, 1e-12, G0, 20, 16, 20, 2, verbose=False); need(t['minlo'] > 0, t)
print(f"high [{G0}, infinity): g l4 >= {t['minlo']:.6f}   (error bound {t['err']:.1e})"); print('ALL CERTIFIED: l4(g) > 0 for every g > 0, V = cos x')
