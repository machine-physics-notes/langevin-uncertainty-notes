"""certifies gD(g0;A) <= U on every cell of cells.jsonl (certD_family) and checks that the cells cover [0.5, 2] without gaps (exact decimals)
usage: finish.py nproc cells.jsonl out.jsonl"""
import json, sys, math
from decimal import Decimal as Dc
from concurrent.futures import ProcessPoolExecutor
def do(r):
    from certD_family import poly, upper, grid
    lo, hi, g0 = r['Alo'], r['Ahi'], r['g0']; al = .008 if g0 > .09 else (.004 if g0 > .04 else .0025); m = max(1, math.ceil((hi-lo)/2/al-1e-9)); w = (hi-lo)/m; best = -1.
    for i in range(m):                                              # m sub-cells, each with its own centre, overlapping by 2e-9
        a, b = lo+w*i-1e-9, lo+w*(i+1)+1e-9; c = round((a+b)/2, 7); u = 9.
        for f in (1., 1.4):
            M, K = grid(g0); u = min(u, upper(poly(c, g0, int(M*f), int(K*f)), c, a, b))
            if u <= r['U']: break
        best = max(best, u)
    return dict(Alo=lo, Ahi=hi, g0=g0, U=r['U'], gD_upper=best, ok=bool(best <= r['U']), lower=r['lower'], ratio=r['lower']/r['Lam4'])
if __name__ == '__main__':
    npr, src, out = int(sys.argv[1]), *sys.argv[2:4]; R = sorted((json.loads(l) for l in open(src)), key=lambda r: r['Alo']); assert not any('FAILED' in r for r in R)
    assert all(Dc(repr(a['Ahi'])) == Dc(repr(b['Alo'])) for a, b in zip(R[:-1], R[1:])); print('cells', len(R), 'cover without gaps', R[0]['Alo'], R[-1]['Ahi'], 'all lower > 0:', all(r['lower'] > 0 for r in R), flush=True)
    with ProcessPoolExecutor(npr) as ex: S = list(ex.map(do, R))
    with open(out, 'w') as f: f.writelines(json.dumps(s)+'\n' for s in S)
    print('gD certified <= U in', sum(s['ok'] for s in S), 'of', len(S)); print('not ok:', [(s['Alo'], s['Ahi'], s['g0'], s['U'], s['gD_upper']) for s in S if not s['ok']])
    for g0 in sorted({s['g0'] for s in S}, reverse=True):
        T = [s for s in S if s['g0'] == g0]; w = min(T, key=lambda s: s['ratio']); print('g0', g0, 'A in', T[0]['Alo'], T[-1]['Ahi'], len(T), 'cells; smallest certified g^3 l4', min(s['lower'] for s in T), 'smallest ratio to Lam4', round(w['ratio'], 4), 'at', w['Alo'])
    print('DONE')
