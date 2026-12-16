"""Recover and verify the immutable CP272 controls."""
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
from subprocess import run
import sys
D=Path(__file__).resolve().parent/'parents'
D.mkdir(exist_ok=True)
base='https://raw.githubusercontent.com/Mnehmos/The-Mnemosyne-Research-Institute/69ca25df37c2f601749af7014c8080b5aca6aae3/research/ERNEST/FLAGSHIP-01/CP272/'
pins={'README.md':'07a46dc1a0b33b7f8971ff1b54586a7e474525b6e5c96fd66e3a914f6ddef282',
      'sidebands272.py':'4d94b8d304977b870d3a3a925b42e154ba1b549ebf5fb45ebffae138b5dc593b',
      'recover272.py':'37faa24c6f0b578087fb0aeb5db41f23e4e04b4e564fb19782d419bf01ba6ad5'}
for n,h in pins.items():
 f=D/n;b=f.read_bytes() if f.is_file() else urlopen(base+n,timeout=30).read()
 assert sha256(b).hexdigest()==h
 if not f.is_file():f.write_bytes(b)
run([sys.executable,str(D/'sidebands272.py')],cwd=D,check=True)
