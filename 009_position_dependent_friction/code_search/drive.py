import subprocess,sys,time,json
from concurrent.futures import ThreadPoolExecutor
B=r'.'
jobs=json.load(open(sys.argv[1])); nw=int(sys.argv[2]); log=open(sys.argv[3],'a')
def run(j):
    r=subprocess.run([sys.executable,B+r'\search.py',*map(str,j)],capture_output=True,text=True); log.write(r.stdout+r.stderr[-600:]); log.flush()
with ThreadPoolExecutor(nw) as ex: list(ex.map(run,jobs))
log.write('ALL DONE\n')
