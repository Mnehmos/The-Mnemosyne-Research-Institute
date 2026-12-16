"""Recover the exact earlier sources from their commit-pinned archive receipts."""
import hashlib,json,urllib.request,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
work=json.load(open('sources.json'))
def fetch(a):
 name,url,blob,sha=a;p=Path(name)
 assert p.parts[0] in ('original241','original261') and '..' not in p.parts and not p.is_absolute()
 p.parent.mkdir(parents=True,exist_ok=True)
 for j in range(3):
  try:
   b=p.read_bytes() if p.exists() else urllib.request.urlopen(url,timeout=15).read()
   assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==blob,(p,blob)
   assert hashlib.sha256(b).hexdigest()==sha,(p,sha)
   if not p.exists():p.write_bytes(b)
   return str(p)
  except Exception:
   if j==2:raise
   time.sleep(1)
with ThreadPoolExecutor(10) as ex:a=list(ex.map(fetch,work))
print('verified',len(a),'pinned upstream Git blobs and SHA-256 hashes')
