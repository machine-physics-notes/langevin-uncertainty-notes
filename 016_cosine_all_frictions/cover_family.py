# covers [Alo, Ahi] x [glo, ghi] by cells certified by family.certify; adaptive in the half-width al. usage: cover_family.py Alo Ahi glo ghi nproc out
import sys, json, os, hashlib
os.environ['THOMAS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'; os.environ['OPENBLAS_NUM_THREADS'] = '1'
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from family import certify
RHO = 0.24
def gcells(glo, ghi):
    r = []; b = ghi
    while b > glo: gc = float(f'{b/(1 + RHO)*1.0005:.6g}'); r.append(gc); b = gc*(1 - RHO)*1.0005
    return r
def job(lo, hi, gc, depth, res):
    Ac = (lo + hi)/2; al = (hi - lo)/2*(1 + 1e-9) + 1e-12; f = 1.35**res
    r = certify(Ac, al, gc, RHO, int((36 + (1 + 3.6*Ac)/gc**.5)*f**.5), int((60 + 50/gc)*(1 + .7*Ac)*f), 24, 7, verbose=False); r.update(lo=lo, hi=hi, depth=depth, res=res); return r
if __name__ == '__main__':
    Alo, Ahi, glo, ghi = map(float, sys.argv[1:5]); npr = int(sys.argv[5]); out = sys.argv[6]; done_ = []
    with ProcessPoolExecutor(npr) as ex, open(out, 'w') as fh:
        todo = set(); ok = bad = 0; here = os.path.dirname(os.path.abspath(__file__)); fh.write(json.dumps(dict(code={f: hashlib.sha256(open(os.path.join(here, f), 'rb').read()).hexdigest() for f in ('family.py', 'cover_family.py', 'thomas_A.py')}, args=sys.argv[1:])) + '\n')
        for gc in sorted(gcells(glo, ghi), reverse=True):
            w = .04 if Alo < 2 else .025; k = int((Ahi - Alo)/w + .999); ed = [Alo + (Ahi - Alo)*i/k for i in range(k + 1)]; todo |= {ex.submit(job, ed[i], ed[i + 1], gc, 0, 0) for i in range(k)}
        while todo:
            done, todo = wait(todo, return_when=FIRST_COMPLETED)
            for f in done:
                r = f.result()
                if r['minlo'] > 0: ok += 1; fh.write(json.dumps(r) + '\n'); fh.flush()
                elif r['depth'] + r['res'] >= 7: bad += 1; print('FAILED', r['lo'], r['hi'], r['gc'], r['minlo'], r['var'], r['err'], flush=True)
                elif r['err'] > .3*r['minval']: todo.add(ex.submit(job, r['lo'], r['hi'], r['gc'], r['depth'], r['res'] + 1))
                else: m = (r['lo'] + r['hi'])/2; todo |= {ex.submit(job, r['lo'], m, r['gc'], r['depth'] + 1, r['res']), ex.submit(job, m, r['hi'], r['gc'], r['depth'] + 1, r['res'])}
    print('certified cells', ok, 'failed', bad)
