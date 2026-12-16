import hashlib,subprocess,sys,urllib.request
from pathlib import Path
p=Path(__file__).resolve().parent
base='https://raw.githubusercontent.com/Mnehmos/The-Mnemosyne-Research-Institute/25e57677eb1aa23b89a44cea2f5adafae733af6d/research/ERNEST/FLAGSHIP-01/CP270/'
pins={'recover270.py':'47de3a6896643080db68d87f9b6ecb9dd01051bf06965f487c75388fb10c8d2e','phase.py':'9d6af27fa4d4aab70509f6677eb30654e35810f79ed999b97c49f352de3dc3c5'}
for n,digest in pins.items():
 f=p/n;b=f.read_bytes() if f.exists() else urllib.request.urlopen(base+n,timeout=45).read()
 assert hashlib.sha256(b).hexdigest()==digest,n
 if not f.exists():f.write_bytes(b)
subprocess.run([sys.executable,'recover270.py'],cwd=p,check=True)
