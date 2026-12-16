from pathlib import Path
import hashlib,urllib.request
from concurrent.futures import ThreadPoolExecutor
files=['run.py','exact.py','verify.py','fetch.py','sources.json','weak.json','compact.json','README.md','PREREG.md','REPLAY.md']
refs='785f30fa1617f60cd501d54134f64e8ad4fd06e4 b6e44e823e50b9de0388cc35117ea4dd10144265 f877502d519d515168fe62f45aa520a24ec1966e 0dda575db965a475ef4f35f1d27d7a018dabc5ef 81d1dd9fd691d66199e9a6136c9ce42368b16dfd 48a8b231f7cd562d8874ff67da2e79526d48e231 1c295c7f1028234ab80dd9544c570fd30becc55a 655c86a8a04e774bb1e349ff83ab6fbf2ad2607c f203dcd764f55fa51eef99ed018ee690f381ffca 3b22bb748559983467719de88eda09802e08c7fa'.split()
base='https://raw.githubusercontent.com/Mnehmos/The-Mnemosyne-Research-Institute/a6a336e71183fe70a377fe7a98d08c89f17830dd/research/ERNEST/FLAGSHIP-01/CP266/'
def go(q):
 f,b=q;p=Path('parent')/f;p.parent.mkdir(exist_ok=True)
 data=p.read_bytes() if p.exists() else urllib.request.urlopen(base+f,timeout=20).read()
 assert hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==b,f
 p.write_bytes(data)
with ThreadPoolExecutor(7) as e:list(e.map(go,zip(files,refs)))
print('verified ten CP266 original Git blobs')
