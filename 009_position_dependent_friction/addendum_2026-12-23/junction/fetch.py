import sys,datetime,urllib.request,ssl,os,re,html
D=os.path.dirname(os.path.abspath(__file__)); L=os.path.join(D,'searches.txt')
def n():
    return sum(1 for l in open(L,encoding='utf8') if l.startswith('REQ')) if os.path.exists(L) else 0
def log(what,st):
    k=n()+1; assert k<=45
    open(L,'a',encoding='utf8').write(f"REQ {k} | {datetime.datetime.now():%Y-%m-%d %H:%M:%S} | {st} | {what}\n"); print('REQ',k,st,what)
if __name__=='__main__':
    if sys.argv[1]=='log': log(sys.argv[3],sys.argv[2]); sys.exit()
    url,out=sys.argv[1:3]; assert n()<45
    try:
        r=urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'research-reader/1.0'}),timeout=60); b=r.read(); st=r.status
    except urllib.error.HTTPError as e: b=e.read(); st=e.code
    except Exception as e: b=b''; st=repr(e)[:80]
    log(url,st); os.makedirs(D+'/src',exist_ok=True)
    if b[:4]==b'%PDF':
        import fitz; t='\n'.join(f'[[page {i+1}]]\n'+p.get_text() for i,p in enumerate(fitz.open(stream=b,filetype='pdf')))
    else:
        t=b.decode('utf8','replace'); t=re.sub(r'(?s)<(script|style).*?</\1>','',t); t=html.unescape(re.sub(r'<[^>]+>',' ',t)); t=re.sub(r'[ \t]+',' ',t); t=re.sub(r'\n\s*\n+','\n',t)
    open(f'{D}/src/{out}.txt','w',encoding='utf8').write(t); print(len(t)); 

