"""Hash-check the pinned CP267 files, then its CP266 and prior sources."""
import json,hashlib,urllib.request,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
src=json.load(open('cp267_inputs.json'))
def fetch(x):
 n,u,blob,sha=x;f=Path(n)
 assert f.parts[0]=='cp267' and '..' not in f.parts and not f.is_absolute()
 f.parent.mkdir(exist_ok=True)
 a=f.read_bytes() if f.exists() else urllib.request.urlopen(u,timeout=20).read()
 assert hashlib.sha1(f'blob {len(a)}\0'.encode()+a).hexdigest()==blob and hashlib.sha256(a).hexdigest()==sha
 if not f.exists():f.write_bytes(a)
with ThreadPoolExecutor(8) as e:list(e.map(fetch,src))
assert len(src)==10
subprocess.run(['python','parent.py'],cwd='cp267',check=True)
subprocess.run(['python','fetch.py'],cwd='cp267/parent',check=True)
print('CP267 and its 66 upstream objects verified.')
