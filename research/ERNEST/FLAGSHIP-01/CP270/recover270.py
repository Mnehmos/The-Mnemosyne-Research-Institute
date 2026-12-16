import hashlib,subprocess,sys,urllib.request
from pathlib import Path
p=Path(__file__).resolve().parent
base='https://raw.githubusercontent.com/Mnehmos/The-Mnemosyne-Research-Institute/a7849156c6fd5bd6a204cd432f78e6701fed1ba1/research/ERNEST/FLAGSHIP-01/CP269/'
for src,dst,digest in [('recover.py','recover269.py','127731393a139a09407e7112545407d5a2cfa3a210398ec0043cd2b98fa569e6'),
 ('sources.json','sources.json','5cbac23a673064f973e50419ee4b54b635d9d9d51344e4e50dc0c169d4c944af')]:
 f=p/dst;v=f.read_bytes() if f.exists() else urllib.request.urlopen(base+src,timeout=45).read()
 assert hashlib.sha256(v).hexdigest()==digest
 if not f.exists():f.write_bytes(v)
subprocess.run([sys.executable,'recover269.py'],cwd=p,check=True)
