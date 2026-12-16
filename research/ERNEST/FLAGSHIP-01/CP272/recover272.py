import hashlib,subprocess,sys,urllib.request
from pathlib import Path
p=Path(__file__).resolve().parent
base='https://raw.githubusercontent.com/Mnehmos/The-Mnemosyne-Research-Institute/e6f44dbb3f2c3c876a2a2527d66da4f621219e00/research/ERNEST/FLAGSHIP-01/CP271/'
n='recover271.py'
f=p/n;b=f.read_bytes() if f.exists() else urllib.request.urlopen(base+n,timeout=45).read()
assert hashlib.sha256(b).hexdigest()=='86afa2d3c8de4a5832419a36eef65503c957e104127e764a474da1b244683d19'
if not f.exists():f.write_bytes(b)
subprocess.run([sys.executable,str(f)],cwd=p,check=True)
