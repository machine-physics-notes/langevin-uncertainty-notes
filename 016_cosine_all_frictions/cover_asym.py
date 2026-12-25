# [Alo, Ahi] x [G0, infinity) by cells of asym.certify, adaptive in A. usage: cover_asym.py Alo Ahi G0 nproc out
import sys, json, os, hashlib
os.environ['OMP_NUM_THREADS'] = '1'; os.environ['OPENBLAS_NUM_THREADS'] = '1'
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from asym import certify
def job(lo, hi, G0, depth):
    A = (lo + hi)/2; r = certify(A, (hi - lo)/2*(1 + 1e-9) + 1e-12, G0, int(20 + 3*A), 20, 22, 6, verbose=False); r.update(lo=lo, hi=hi, depth=depth); return r
if __name__ == '__main__':
    Alo, Ahi, G0 = map(float, sys.argv[1:4]); k = int((Ahi - Alo)/.04 + .999); ed = [Alo + (Ahi - Alo)*i/k for i in range(k + 1)]; ok = bad = 0; mn = 9; here = os.path.dirname(os.path.abspath(__file__))
    with ProcessPoolExecutor(int(sys.argv[4])) as ex, open(sys.argv[5], 'w') as fh:
        fh.write(json.dumps(dict(code={f: hashlib.sha256(open(os.path.join(here, f), 'rb').read()).hexdigest() for f in ('asym.py', 'family.py', 'cover_asym.py')}, args=sys.argv[1:])) + '\n')
        todo = {ex.submit(job, ed[i], ed[i + 1], G0, 0) for i in range(k)}
        while todo:
            done, todo = wait(todo, return_when=FIRST_COMPLETED)
            for f in done:
                r = f.result()
                if r['minlo'] > 0: ok += 1; mn = min(mn, r['minlo']); fh.write(json.dumps(r) + '\n'); fh.flush()
                elif r['depth'] < 6: m = (r['lo'] + r['hi'])/2; todo |= {ex.submit(job, r['lo'], m, G0, r['depth'] + 1), ex.submit(job, m, r['hi'], G0, r['depth'] + 1)}
                else: bad += 1; print('FAILED', r)
    print('cells', ok, 'failed', bad, 'min g*l4', mn)
