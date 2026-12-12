from pathlib import Path
import json
for a in map(json.loads,Path('data.jsonl').read_text().splitlines()):
 for k,q in enumerate(a['runs']):
  b={x:v for x,v in a.items() if x!='runs'}
  b['run']=q
  Path(f"data-{a['mode']}-{k+1}.json").write_text(json.dumps(b,separators=(',',':')))
