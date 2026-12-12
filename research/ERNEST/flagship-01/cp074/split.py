from pathlib import Path
for stem in ('cases','energy','tail'):
 p=Path(stem+'.jsonl');lines=p.read_text().splitlines(keepends=True)
 for i in range(0,len(lines),7):
    Path(f'{stem}-{i//7+1}.jsonl').write_text(''.join(lines[i:i+7]))
