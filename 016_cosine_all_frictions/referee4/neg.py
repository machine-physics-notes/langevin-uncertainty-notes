"""Negative controls for vcell: larger g1, wider cell, one coefficient changed, certificate of a neighbour; and the largest g1 / width at which each still certifies, against the truth."""
import json, os, sys, copy
from vcell_path import H0
from vcell import cell, form
from solver import solve
def load(f): return [json.loads(z) for z in open(os.path.join(H0, '..', 'low1', 'family', f)) if z.endswith('\n')]
def show(r):
    if r is None: return 'REFUSED (side condition)'
    x = float(r.lower()); return ('%.5f ' % x)+('positive' if r > 0 else 'NOT positive')
for f, i in (('s_a.jsonl', 2), ('s_c.jsonl', 0), ('s_d.jsonl', 36)):
    L = load(f); C = L[i]; lo, hi, g = C['lo'], C['hi'], C['g1']; m = (lo+hi)/2; w = hi-lo
    print(f, i, '[%.5f,%.5f]' % (lo, hi), 'as stored', show(cell(C, lo, hi, g)), flush=True)
    for q in (1.2, 2, 4, 10): print('   g1 x', q, show(cell(C, m, m, g*q)))
    for q in (2, 4, 8): a, b = max(m-w*q/2, .05), m+w*q/2; print('   width x', q, show(cell(C, a, b, g)))
    for d in (-6, -2, 2, 6):
        a = m+d*w
        if a > .06: print('   used at A = %.5f (own cell centre %.5f)' % (a, m), show(cell(C, a, a, g)))
    for key, fac in (('a1', 1.5), ('S', .7), ('S', 1.5), ('Lb', .9), ('Lb', 1.3), ('eta1', -1), ('Ls', .5), ('c', 1.3)):
        K = copy.deepcopy(C); K[key] *= fac; print('   ', key, 'x', fac, show(cell(K, lo, hi, g)))
    K = copy.deepcopy(C); K['e'][1][0] += .5; print('    e[1][0] + 0.5', show(cell(K, lo, hi, g)))
    K = copy.deepcopy(C); K['e1'][1][0] += .5; print('    e1[1][0] + 0.5', show(cell(K, lo, hi, g)), flush=True)
