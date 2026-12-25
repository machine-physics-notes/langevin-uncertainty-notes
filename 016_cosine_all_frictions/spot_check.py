"""Every recorded middle cell of Theorem 2, at one random point, against the solver of note 008 (other code, other method): the certified bound must lie below the true value."""
import json, os, random, sys, time
here = os.path.dirname(os.path.abspath(__file__))
for d in ('note008', '../008_low_friction_uncertainty_relation'): sys.path.insert(0, os.path.join(here, d))
from k4 import K4
random.seed(20261224); t0 = time.time(); worst = 9; n = 0; bad = 0
cells = [json.loads(l) for f in ('fam_1.jsonl', 'fam_2.jsonl') for l in open(os.path.join(here, f)) if '"gc"' in l]
grid = lambda g: K4(18, 180 if g < .1 else 120 if g < .3 else 50)
for r in cells:
    A = r['A'] + random.uniform(-1, 1)*r['al']; g = random.uniform(r['ga'], r['gb']); out = grid(g).solve([(A, 0.)], g)
    l4 = out[1]; res = max(globals().get('res', 0), out[2])
    n += 1; bad += not (0 < r['minlo'] <= l4); worst = min(worst, r['minlo']/l4 if l4 > 0 else -1); mx = max(r['minlo']/l4, globals().get('mx', 0))
print('cells', n, ' violations', bad, ' certified/true ratio from', worst, 'to', mx, ' seconds', round(time.time() - t0), ' worst resolution defect of the comparison solver %.1e' % res)
