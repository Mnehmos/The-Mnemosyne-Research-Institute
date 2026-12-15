from pathlib import Path
import json
from envelope import upper
cases={}
for l,h,caps,d in [(36,36,[6,10,14,18],.004),(36,36,[10,18],.002),(24,36,[10,18],.004),(36,48,[10,18],.004),(48,36,[10,18],.004)]:
 rows,_,_=upper(l,h,caps,d)
 cases[f'{l}-{h}-{d}']=rows
 Path('envelope.json').write_text(json.dumps(cases,indent=1)+'\n')
