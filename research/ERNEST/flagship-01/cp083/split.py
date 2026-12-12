from pathlib import Path
import json
r=json.loads(Path('data.json').read_text()); p=json.loads(Path('physical.json').read_text())
s=r.pop('random')
parts={'data-core':r,'data-random':s}
rows=p.pop('samples')
parts['data-physical-meta']=p
for i in range(0,len(rows),14):
    parts[f'data-physical-{i//14+1}']=rows[i:i+14]
for k,v in parts.items():Path(k+'.json').write_text(json.dumps(v,indent=2)+'\n')
