import sys, os; sys.path.insert(0, '..'); sys.dont_write_bytecode = True
import json, middle
L = sorted([json.loads(l) for l in open('../cover_A.jsonl')], key=lambda r: r['gc'])[int(sys.argv[1])]
r = middle.certify(L['gc'], .24, L['K'], L['N'], L['J'], verbose=False); print('bottom cell', L['ga'], L['gb'], 'published', L['minlo'], 'rerun', r['minlo'], r['sec'])
