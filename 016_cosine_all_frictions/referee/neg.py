"""Referee: controls for middle.py (imported, patched in memory) and point comparisons with fe.py."""
import sys, os, json, math, numpy as np; sys.path.insert(0, '..'); sys.dont_write_bytecode = True
import middle, scipy.sparse as sp
from fe import FE
def show(tag, r): print(f"{tag:34s} gD {r['gD']:+.6f} g3l4 {r['g3l4']:+.6f} R1 {r['R1']:.1e} R2 {r['R2']:.1e} err {r['err']:.1e} minlo {r['minlo']:+.4g}", 'CERTIFIED' if r['minlo'] > 0 else 'rejected', flush=True)
base = (1.0, .2, 40, 108, 24)
show('unpatched', middle.certify(*base, verbose=False))
o_ops, o_bes = middle.ops, middle.bessel
def ops_mod(sinfac=1.0, fric=1.0):
    def f(par, K, N, K2, N2):
        A, Nn, V = o_ops(par, K, N, K2, N2)
        if sinfac != 1.0:                       # isolate d_x part by differencing: A = A_dx + A_sin ; mode diagonal part is d_x
            C = A.tocoo(); M, M2 = K + 1, K2 + 1; diag = (C.row % M2) == (C.col % M)
            d = np.where(diag, C.data, sinfac*C.data); A = sp.csr_matrix((d, (C.row, C.col)), A.shape)
        return A, Nn*fric, V
    return f
middle.ops = ops_mod(sinfac=-1.0); show('sin x sign flipped (ops only)', middle.certify(*base, verbose=False))
middle.ops = ops_mod(fric=-1.0); show('friction sign flipped', middle.certify(*base, verbose=False))
middle.ops = ops_mod(sinfac=0.0); show('V=0 in ops, cos-moments kept', middle.certify(*base, verbose=False))
def flat(M): B = np.zeros(M); B[0] = 1; return B, 1e-300
middle.bessel = flat; show('V=0 consistently (l4=0)', middle.certify(*base, verbose=False))
for g in (.1, 10., 60.):
    r = None
    middle.ops = ops_mod(sinfac=0.0); show(f'V=0 consistently g={g}', middle.certify(g, .2, 24, int(60 + 48/g), 24, verbose=False))
middle.ops, middle.bessel = o_ops, o_bes
middle.ops = ops_mod(sinfac=1.01); show('sin x coefficient 1.01', middle.certify(*base, verbose=False)); middle.ops = o_ops
# too coarse a solver must not certify
show('K=6 N=12 too coarse', middle.certify(1.0, .2, 6, 12, 24, verbose=False)); show('g=.1 N=60 too coarse', middle.certify(.1, .24, 24, 60, 24, verbose=False))
# recompute published cells, compare with FE at centre and at both ends of the cell
L = [json.loads(l) for f in ('../cover_A.jsonl', '../cover_H.jsonl') for l in open(f)]
L = sorted([r for r in L if r['gc'] > .04], key=lambda r: r['gc'])
for r in L[::3]:
    c = middle.certify(r['gc'], .24, r['K'], r['N'], r['J'], verbose=False); tru = []
    for g in (r['ga'], r['gc'], r['gb']):
        D, a, b = FE(g, M=16, p=5).run(); tru.append(a)
    print(f"gc {r['gc']:.5g} published minlo {r['minlo']:.6g} rerun {c['minlo']:.6g} | FE min of 3 {min(tru):.6g} centre g3l4 {r['g3l4']:.8g} FE {r['gc']**3*tru[1]:.8g}", 'OK' if r['minlo'] <= min(tru) else 'FATAL', flush=True)
