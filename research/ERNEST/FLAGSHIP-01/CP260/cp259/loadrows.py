import json
from pathlib import Path
def loadrows():
    if Path('proposals.json').exists():
        return json.load(open('proposals.json'))
    return [a for f in sorted(Path('.').glob('proposals_*.json')) for a in json.load(open(f))]
