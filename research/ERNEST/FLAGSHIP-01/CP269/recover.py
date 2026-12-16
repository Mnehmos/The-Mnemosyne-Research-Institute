"""Recover or verify pinned CP268 source objects, then transitive parents."""
import hashlib,urllib.request,subprocess,json,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
p=Path(__file__).resolve().parent
def fetch(row):
 rel,url,blob,digest=row
 f=p/rel
 f.parent.mkdir(parents=True,exist_ok=True)
 v=f.read_bytes() if f.exists() else urllib.request.urlopen(url,timeout=45).read()
 assert hashlib.sha1(f'blob {len(v)}\0'.encode()+v).hexdigest()==blob and hashlib.sha256(v).hexdigest()==digest, rel
 if not f.exists(): f.write_bytes(v)
with ThreadPoolExecutor(4) as pool:
 list(pool.map(fetch,json.loads((p/'sources.json').read_text())))
subprocess.run([sys.executable,'recover.py'],cwd=p/'cp268',check=True)
