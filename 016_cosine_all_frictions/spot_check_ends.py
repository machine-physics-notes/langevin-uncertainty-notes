"""The cells at the two ends of the friction range against the solver of note 008: top cells at one random friction in [4.9, 60], low cells at their largest friction (every fourth cell)."""
import glob, json, os, random, sys, time
here = os.path.dirname(os.path.abspath(__file__))
for d in ('note008', '../008_low_friction_uncertainty_relation'): sys.path.insert(0, os.path.join(here, d))
from k4 import K4
random.seed(7); t0 = time.time(); S = K4(14, 40); q = []; res = 0
for l in open(os.path.join(here, 'asym_A.jsonl')):
    r = json.loads(l)
    if 'code' in r: continue
    A = r['A'] + random.uniform(-1, 1)*r['al']; g = 4.9*(60/4.9)**random.random(); D, l4, bad = S.solve([(A, 0.)], g); q.append(r['minlo']/(g*l4)); res = max(res, bad)
print('top cells', len(q), ' violations', sum(not 0 < x <= 1 for x in q), ' certified/true', min(q), 'to', max(q), ' defect %.1e' % res)
low = 'low1' if os.path.isdir(os.path.join(here, 'low1')) else 'low'; q = []; res = 0
for f in sorted(glob.glob(os.path.join(here, low, 'family', '[su]_?.jsonl'))):
    for i, l in enumerate(open(f)):
        r = json.loads(l)
        if i % 4: continue
        A = random.uniform(r['lo'], r['hi']); g = r['g1']; D, l4, bad = K4(20, 360 if g < .1 else 240).solve([(A, 0.)], g); b = r.get('lb', r.get('bound', r.get('val'))); q.append(float(b)/(g**3*l4)); res = max(res, bad)
print('low cells', len(q), ' violations', sum(not 0 < x <= 1 for x in q), ' certified/true', min(q), 'to', max(q), ' defect %.1e' % res, ' seconds', round(time.time() - t0))
