import json
from pathlib import Path
r=json.loads(Path('audit.json').read_text())
parts={k:v for k,v in r.items() if k!='random'}
parts={'core':parts,**{f'random-{i//7+1}':r['random'][i:i+7] for i in range(0,len(r['random']),7)}}
for k,v in parts.items():
    Path(f'data-{k}.json').write_text(json.dumps(v,indent=2)+'\n')
