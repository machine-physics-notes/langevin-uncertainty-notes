import json,sys,io,re
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf8')
D=sys.argv[1]+'/src/'
def ab(w):
    i=w.get('abstract_inverted_index')
    if not i: return None
    return ' '.join(k for _,k in sorted((p,k) for k,v in i.items() for p in v))
for f in ('oa78','oaRC','oaB'):
    try: j=json.loads(open(D+f+'.txt',encoding='utf8').read())
    except Exception as e: print(f,e); continue
    for w in j.get('results',[j]): print(f,w['title'],w['doi'],w['publication_year'],w['open_access'].get('oa_url'),'\n   ',ab(w))
