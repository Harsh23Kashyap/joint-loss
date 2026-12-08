"""Build a sharded saved-result inspector; no scientific calculations run here."""
from pathlib import Path
import hashlib,json,shutil
ROOT=Path(__file__).resolve().parent
site=ROOT/'website';site.mkdir(exist_ok=True);data=site/'data';data.mkdir(exist_ok=True)
cases=json.loads((ROOT/'inputs/cohort.json').read_text());rows=json.loads((ROOT/'results/study.json').read_text());summary=json.loads((ROOT/'results/summary.json').read_text());seal=json.loads((ROOT/'inputs/seal.json').read_text());chunks={};index=[]
for start in range(0,len(cases),90):
 name=f'group-{start//90+1:02}.json';b=(json.dumps(rows[start:start+90],separators=(',',':'))+'\n').encode();(data/name).write_bytes(b);chunks[name]=dict(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
 for c,r in zip(cases[start:start+90],rows[start:start+90]):index.append(dict(**c,metrics=r['metrics'],chunk=name))
(data/'index.json').write_text(json.dumps(dict(cases=index,chunks=chunks,summary=summary,seal=seal),separators=(',',':'))+'\n')
for f in (ROOT/'src').glob('*'):
 if f.is_file():shutil.copy(f,site/f.name)
shutil.copy(ROOT/'PROTOCOL.md',site/'PROTOCOL.md')
(site/'404.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8"><title>Page not found — Joint Loss</title><body><h1>This page is outside the study.</h1><a href="/joint-loss/">Return to Joint Loss</a></body></html>\n')
print('Built',len(chunks),'result shards;',len(index),'contexts')
