from pathlib import Path
import json
r=json.loads(Path('audit.json').read_text())
s=r.pop('scans')
for i,a in enumerate(s):Path(f'data-scan-{i+1}.json').write_text(json.dumps(a,indent=2)+'\n')
Path('data-core.json').write_text(json.dumps(r,indent=2)+'\n')
