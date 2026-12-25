import json, os
from fractions import Fraction as Fr
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'low1', 'family')
allc = []
for f in ('s_a.jsonl', 's_b.jsonl', 's_c.jsonl', 's_d.jsonl', 's_e.jsonl', 'u_a.jsonl', 'u_b.jsonl', 'u_c.jsonl', 'u_d.jsonl'):
    L = [json.loads(l) for l in open(os.path.join(B, f)) if l.endswith('\n')]
    m = min(L, key=lambda c: c['bound'])
    print(f, len(L), 'g1', sorted(set(c['g1'] for c in L)), 'A', L[0]['lo'], L[-1]['hi'], 'contiguous', all(a['hi'] == b['lo'] for a, b in zip(L, L[1:])),
          'min %.5f at %.5f' % (m['bound'], m['lo']), 'MK', set((c['M'], c['K']) for c in L))
    for i, c in enumerate(L): c['src'] = (f, i); allc.append(c)
S = sorted((c for c in allc if c['g1'] >= .05), key=lambda c: c['lo']); x = S[0]['lo']
print('first lo', repr(x), ' 1/10 inside?', Fr(x) <= Fr(1, 10), 'excess', float(Fr(x) - Fr(1, 10)))
for c in S:
    if c['lo'] <= x < c['hi']: x = c['hi']
print('cover to', x, x >= 3)
