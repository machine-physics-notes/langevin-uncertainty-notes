# Theorem 2: do the recorded cells cover [0.1, 3] x (0, infinity)? Uses the numbers the certifying programs used (A half width al, ga, gb), not the nominal ones.
import hashlib, json, os, re
from fractions import Fraction as Fr
LO, HI = Fr('0.1'), Fr(3)
def need(ok, what):
    if not ok: raise SystemExit('GAP: ' + str(what))
def same(f, h):                                          # recorded hash = file on disk, whatever its line ends
    b = open(f, 'rb').read().replace(b'\r\n', b'\n')
    need(any(hashlib.sha256(x).hexdigest().startswith(h) for x in (b, b.replace(b'\n', b'\r\n'))), ('file changed since the run', f))
def cover(iv, lo, hi, tag):
    e = lo
    for a, b in sorted(iv):
        if a > e: need(False, (tag, float(e), float(a)))
        e = max(e, b)
    need(e >= hi, (tag, 'ends at', float(e)))
n, codes, ends, small = 0, [], [], []
# low end, from the output of verify_all.py: certified on (0, g1] for A in [lo, hi], every cell re-evaluated
lowend = {}; base = 'low1/family/' if os.path.isdir('low1') else 'low/family/'
for l in open(base + 'out_verify_all.txt'):
    m = re.match(r'g1 = ([0-9.]+)  cells (\d+)  failed 0  covered from ([0-9.]+) to ([0-9.]+)  COMPLETE', l)
    if m:
        files = json.loads(re.search(r'files ({.*?})', l)[1].replace("'", '"')); need('vcell.py' in files, l)
        for f, h in files.items(): same(base + f, h)
        lowend[(Fr(m[3]), Fr(m[4]))] = float(m[1]); print('low end: A in [%s, %s], g up to %s, %s cells' % (m[3], m[4], m[1], m[2]))
need(re.search(r'contains 1/10  g1 0.05 .*positive True', open(base + 'out_edge.txt').read()), 'edge.py: the low cover starts at the float 0.1, a hair above 1/10')
for files, lo, hi, key in ((('fam_1.jsonl',), LO, Fr(2), (LO, HI)), (('fam_2.jsonl',), Fr(2), HI, (Fr(2), HI))):
    glow = lowend.get(key, 0.); need(glow > 0, ('no low end for', key))
    rows, iv = {}, []
    for f in files:
        for l in open(f):
            r = json.loads(l)
            if 'code' in r: codes.append(r['code']); continue
            need(r['minlo'] > 0, r); n += 1; rows.setdefault(r['gc'], []).append(r); small.append(r['minlo']*r['ga']**3)
    for gc, L in rows.items():
        c = [(Fr(r['A']) - Fr(r['al']), Fr(r['A']) + Fr(r['al'])) for r in L]
        try: cover(c, lo, hi, ('middle row', gc))
        except SystemExit as e: print('row not used:', e); continue
        iv.append((max(r['ga'] for r in L), min(r['gb'] for r in L)))
    iv.sort(); need(iv and iv[0][0] < glow*(1 - 1e-9), ('bottom', iv[:1], glow)); e = iv[0][1]
    for c, d in iv[1:]: need(e*(1 - 1e-9) > c, (e, c)); e = max(e, d)
    ends.append((iv[0][0], e)); print('A in', [float(lo), float(hi)], ':', len(iv), 'friction rows from', iv[0][0], 'to', e)
need(all(c == codes[0] for c in codes), 'different code versions')
for f, h in codes[0].items(): same(f, h)
top = [json.loads(l) for l in open('asym_A.jsonl')]
for f, h in top.pop(0)['code'].items(): same(f, h)
need(all(r['minlo'] > 0 for r in top), 'top'); G0 = max(r['G0'] for r in top)
cover([(Fr(r['A']) - Fr(r['al']), Fr(r['A']) + Fr(r['al'])) for r in top], LO, HI, 'top'); need(all(e*(1 - 1e-9) > G0 for _, e in ends), (ends, G0))
print('middle cells', n, '; top cells', len(top), 'from g =', G0)
print('smallest certified g^3 l4 in the middle:', min(small), ' smallest certified g l4 at the top:', min(r['minlo'] for r in top)); print('all recorded code and data hashes match the files on disk'); print('NO GAP')
